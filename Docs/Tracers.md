# 二维 PeleC 在线粒子追踪

粒子随计算坐标系里的流速运动，不向流场添加源项。支持二维 CPU、Cartesian、无嵌入边界的算例，可用 MPI、OpenMP、AMR 子循环和动态重划网格。默认关闭。下文以双精度为例。

## 先跑一个小算例

从 PeleC 根目录执行。需要已初始化的子模块、C++20 编译器和 MPI。

```bash
cmake -S . -B Build/tracer-2d -DPELE_DIM=2 -DPELE_ENABLE_PARTICLES=ON \
    -DPELE_ENABLE_MPI=ON -DPELE_ENABLE_OPENMP=ON -DCMAKE_BUILD_TYPE=Release
cmake --build Build/tracer-2d -j 6 --target PeleC-Sod
cd Exec/RegTests/Sod
export OMP_NUM_THREADS=2
mpiexec -n 2 ../../../Build/tracer-2d/Exec/RegTests/Sod/PeleC-Sod tracers.inp
python3 ../../../Tools/read_tracers.py tracers --batch 0 --seed 8 -o particle.csv
```

这个例子关闭全场 plotfile，保留检查点。第一次投放的第 8 号粒子从 `x=0.52` 开始，CSV 有 21 个采样点。去掉 `--batch 0 --seed 8` 可导出全部 1,320 条。Sod 的时间、长度和压力数值只用于验证程序。

## 加到已有算例

先确认编译所用的 PeleC 包含 `Source/Tracers.cpp` 和 `Tools/read_tracers.py`。切换 Git 分支不会更新已编好的可执行文件。建议给带粒子和不带粒子的版本各留一个编译目录，避免复用同名程序和旧目标文件。需要追踪时既要在编译时启用粒子支持，也要在输入文件里写 `tracer.enabled = 1`。省略该项或设为 0 就不会投放粒子或因为追踪而改变时间步长。

GNU Make 算例保持原有的化学机理和输运模型。确认 `DIM = 2`、`USE_MPI = TRUE`、`USE_CUDA = FALSE`，在算例目录编译。已有同配置的 SUNDIALS 时可省略第一条。

```bash
make TPL USE_PARTICLES=TRUE
make -j 6 USE_PARTICLES=TRUE
```

也可以在 GNUmakefile 引入 `Exec/Make.PeleC` 前加 `USE_PARTICLES = TRUE`。无需设置喷雾燃料数。

将下面的示例加到输入文件。假设计算域内初始波面在 `x=2 cm` 附近，未反应气体从右向左流动。投放位置、时间和组分需按实际算例调整。若只投放一次，删除 `seed_interval` 和 `seed_stop` 两行。

```ini
tracer.enabled = 1
tracer.seed_x = 2.1
tracer.ny = 32
tracer.seed_start = 0
tracer.seed_interval = 1.e-6
tracer.seed_stop = 9.e-6
tracer.sample_interval = 1.e-8
tracer.output_interval = 1.e-6
tracer.negative_y_tol = 1.e-12
tracer.species = H2 O2 H2O OH
tracer.output_dir = tracers
```

- `seed_x` 可以写多个 x 坐标。每个 x 沿 y 均匀放 `ny` 个点，默认 1 个，位于各分段中点。也可用 `tracer.seed_y = -0.5 0.5` 代替 `ny`，与所有 x 组合。坐标范围含下界、不含上界。
- `seed_start`、`seed_stop` 控制投放。所有批次共用 `sample_start + k × sample_interval` 的采样时刻，`sample_start` 默认 0，`sample_stop` 默认不限。时刻重合时先投放再采样。
- `record_delay` 和 `record_duration` 分别指定每批自投放起延迟多久开始记录、持续记录多久。默认立即开始且持续记录。所有窗口均含端点。超过 `max_age` 的粒子移除，默认不限制年龄。周期边界自动回绕，走出非周期边界即结束轨迹。
- `species` 采用编译机理中的组分名，省略时写全部。每条记录占 `8 × (16 + 输出组分数)` 字节，启用压力触发后另加 24 字节。长期连续投放要控制 `max_age` 或 `seed_stop`。
- 默认 `tracer.interpolation = weno5`、`tracer.integrator = cn`，也可分别选 `cic`、`midpoint`。
- 投放和采样会让粗层时间步在必要时缩短到目标时刻，即便指定了 `pelec.fixed_dt`。采样越密，计算量可能越大。与无粒子结果对照时应核对实际时间步。固定步长对照可把采样间隔、重复投放间隔和起始时刻设成粗层步长的整数倍。程序会容许时间累加产生的微小舍入误差。全场 plotfile 和检查点频率独立设置。

## 按压力开始、按温度或压力窗口结束

在上面的输入中加入以下各行即可启用。这里的 `p0` 仅以 1 atm 为例，必须替换为算例未扰动来流压力。所有时间采用秒。

```ini
tracer.p0 = 1.01325e6
tracer.pressure_rtol = 0.01
tracer.shock_window = 10.e-6
tracer.T_comb = 1700
tracer.comb_window = 5.e-6
tracer.pretrigger = 1
tracer.thermo = pTY
```

1. 每个粒子首次采到 `p > p0 × (1 + pressure_rtol)` 时开始记录。默认补存前一个采样点，可用 `pretrigger = 0` 关闭。未触发的轨迹不写盘。触发前的高温不启动第二个计时器。
2. 从压力触发这一行起，首次 `T >= T_comb` 时启动第二个计时器。降温、降压或再次穿波都不重置。若两个条件同时满足，两个计时器同时启动。`T_comb = 0` 可关闭温度计时。
3. 截止时间取压力触发后 10 μs 与温度触发后 5 μs 的较早值。未达温度阈值时只用压力窗口。窗口结束即停止推进并移除粒子。端点落在采样时刻时保留该行，否则保留截止前最后一个采样点。
4. CSV 末尾的 `t_trigger`、`t_combustion`、`window_end` 分别是两次触发时刻及当时的预计截止时刻。尚未触发的字段为 −1。补存行的三个字段均为 −1。离域、`max_age`、全局 `sample_stop` 和计算终止可能提前截断数据。

设置 `p0` 时不能再设置非零 `record_delay` 或有限 `record_duration`。`max_age` 从出生算起，若使用它兜底，需留足从投放到过波的时间。压力与温度阈值只用于管理窗口。二维流场中，其他压缩波也可能触发压力阈值，单纯激波压缩也可能达到 1700 K。

在 `Exec/RegTests/Sod` 中用 `tracer-window.inp` 替换首例的 `tracers.inp` 即可验证。此例为调整量纲后的惰性激波管，用于测试 1700 K 触发和两个计时器。可用 `--batch 0 --seed 2` 导出单粒子记录。

## 热力学与输出频率

- `tracer.negative_y_tol` 是粒子插值后、归一化前的质量分数负值容限，无量纲，默认 `1.e-12`。必须是有限非负数，设为 `0` 时不接受负值。它与化学积分的 `ode.atol` 相互独立。续算保持该值不变，原有检查点对应默认值。
- 对全机理的每个组分，若 `-negative_y_tol ≤ Y < 0`，仅将粒子样本中的该值置零，然后对全部组分归一化。即使只输出部分组分也执行相同检查。若有更小的负值或非有限值，WENO5 会先回退到双线性插值。双线性仍失败时，日志会列出该次插值的异常组分名称、原始值、容限及粒子时间、编号、坐标和网格层，然后停算。温度、压力、密度和组分总和仍须有限且为正。
- 用 `(int(flags) & 32) != 0` 判断最终样本是否截断过负值。仅被丢弃的 WENO5 结果发生截断时不会置此位。若回退后也截断，标志含 `8 | 32`。此操作不会回写流场或改变粒子推进速度。
- 默认 `tracer.thermo = pTY`。保留插值得到的压力和温度，对全组分质量分数做归一化后，调用当前机理的状态方程计算粒子密度。选择少量输出组分不影响密度计算。流场和粒子速度不受这个选项影响。激波内数值过渡层的状态仍需谨慎解释。
- `tracer.thermo = independent` 恢复旧版密度独立插值。接续旧版粒子检查点时使用此项，续算中不能切换热力学模式。
- `sample_interval` 决定触发判定和记录的物理时间分辨率。`output_interval` 决定成批写盘的模拟时间间隔，默认等于 128 个采样间隔，必须不小于采样间隔。上例每 10 ns 采样、每 1 μs 写盘，保留窗口内所有样本。增大写盘间隔减少写入次数，数据总量仍由采样间隔与记录窗口决定。
- 写盘不限制流场步长。若到期时没有采样，在下一个采样点写盘。检查点、采样结束和正常退出也会刷新缓冲区。每个进程的常规和补存缓冲区分别达到 32 MiB 时提前写出。续算可改变 `output_interval`。

## 读取和续算

每次运行在 `tracer.output_dir` 下新建 `run_000000`、`run_000001` 等目录。每个写数据的 MPI 进程使用 `rank_*.bin`，补存行另写 `prior_*.bin`。保留 Header 和所有分片。随附的读取脚本自动合并两类数据，只需要 Python 3 标准库。

```bash
python3 /path/to/PeleC/Tools/read_tracers.py tracers -o all.csv
python3 /path/to/PeleC/Tools/read_tracers.py tracers --batch 2 --seed 7 -o one.csv
```

- 用 `(batch, seed)` 串起同一粒子。两者都从 0 开始，先遍历第一个 x 的所有 y，再换下一个 x。`cpu,id` 是 AMReX 出生标识，`sample` 是全局采样编号，`birth` 是投放时刻，`level` 是采样时所在层。
- PeleC 常用 CGS 单位。时间为 s，`x,y` 为 cm，`u,v` 为 cm/s，`rho` 为 g/cm³，`T` 为 K，`p` 为 dyn/cm²，`Y(...)` 为质量分数。默认输出计算系数据。若计算系沿 x 匀速平移，且两系在零时刻重合，可在读取命令后加 `--frame-speed V`，用带符号的速度（cm/s）替换 V，附加 `x_lab=x+V*time` 和 `u_lab=u+V`。此选项不适用于变速、跳移或需要展开周期坐标的情形。
- `flags` 可按位组合。1 表示自上次记录以来推进用到了粗层填充值，2 表示 CN 未收敛而采用显式校正值，4 表示本次采样涉及粗层填充，8 表示热力学量和组分改用线性插值，16 表示模板越过计算域边界（含周期边界），32 表示最终样本有负质量分数被截为零。压力突跃留给后处理判断。激波附近的峰值仍需做网格与时间分辨率检查。
- 续算使用原有的 `amr.restart=检查点目录`。需保留原粒子参数、原轨迹目录和检查点中的 `TracerState`、`Tracers/`，可更换 MPI 进程数。无粒子状态的旧检查点不能直接恢复粒子。读取脚本默认沿最新一次运行回溯，自动排除旧分支上回滚后的数据。`--run 0` 可查看最初的运行，`--by-rank` 可减少同时打开的文件数，此时输出不按时间排序。
- 异常中断时请从完整检查点恢复。不同计算建议使用不同输出目录。

## 回归测试

从仓库根目录执行，测试在临时目录运行。仅验证 Sod 时可省略 TGReact 目标与参数。

```bash
cmake --build Build/tracer-2d -j 6 --target PeleC-Sod PeleC-TGReact
python3 Tests/test_tracers.py Build/tracer-2d/Exec/RegTests/Sod/PeleC-Sod \
    --tgreact Build/tracer-2d/Exec/RegTests/TGReact/PeleC-TGReact
```
