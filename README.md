# 热条周期脉冲试验 · 批算求解库与热胀修正服务

面向热条周期脉冲试验台架的零依赖 C++17 求解库与 HTTP/CLI 服务，包含两套 API：

1. **温度批算 API**（原有）：一次提交最多 **32 组**周期参数，按一维热方程计算
   温度场的**周期稳态**，逐组返回距左端 **1/4** 处的**最高采样温升**与全部
   **禁采相位段**。
2. **热胀修正 API**（新增）：输入周期、通电时长与最多 **32 段标距**（每段给出
   两端位置和一轮 **2000** 个相机总伸长读数），可选最多 **32 笔** `x=1/4`
   测温闭区间记录；在共用热源强度 `S∈[0.8,1.2]` 下分离热胀，逐段给出扣除热胀后
   机械伸长**峰峰值的可达最小值/最大值**（端点绝对误差 ≤ 1e-7），测温记录无
   共同强度时**整批报测温矛盾**。

交付物：

- `include/thermal_batch/thermal_batch.hpp` —— 温度批算 C++17 API（台架直接链接）；
- `include/thermal_batch/thermal_batch_c.h` —— 批算等价 C ABI；
- `include/thermal_batch/thermal_correction.hpp` —— **热胀修正 C++17 API**；
- `include/thermal_batch/thermal_correction_c.h` —— **热胀修正 C ABI**；
- `src/thermal_batch.cpp` —— 无依赖的谱方法周期稳态求解核心；
- `src/thermal_correction.cpp` —— 热胀空间积分、测温可行性与峰峰值极值核心；
- `src/app.cpp` + `src/minjson.hpp` —— 零第三方依赖的 HTTP 服务与命令行；
- `Dockerfile` + `docker-compose.yml` —— `docker compose up --build` 一键启动
  同时提供两套 API 的试算/修正服务；
- `test/`、`examples/`、`tools/`、`scripts/` —— 共 124 项断言的测试、
  C++/C 链接示例、独立交叉验证与端到端脚本。

---

## 第一部分 · 热胀修正 API（本次新增）

### C1. 物理模型与修正数学

沿用原热条模型与周期稳态采样相位（条长、热扩散率均归一为 1，
`x∈[0,1]`，两端温升恒 0；周期 `P` 从相位 0 通电 `w`，仅中间五分之一
`x∈[0.4,0.6]` 有热源；2000 个采样相位 `k=0..1999`，相位 `k/2000`，
时刻 `t_k=k·P/2000`）。单位强度热源下的周期稳态温度场记为 `T₁(x,t)`，
谱解与批算核心完全相同（正弦特征展开，默认 600 模态；修正核心默认
1200 模态，标距积分对模态数极不敏感，600 与 4000 模态结果差 < 1e-15）。

真实热源强度为同一试件整轮共用的未知量 `S∈[0.8,1.2]`，温度场线性缩放：

```
T(x,t; S) = S · T₁(x,t)
```

线膨胀系数取 1，标距段 `s=[a_s,b_s]` 的热伸长等于标距内温升的空间积分：

```
E_th,s(k; S) = ∫_{a_s}^{b_s} T(x,t_k; S) dx
             = S · E_s(k),
E_s(k)       = Σ_{n 奇} a_n(t_k) · (cos(nπ a_s) − cos(nπ b_s)) / (nπ)
```

相机读到的总伸长为机械伸长与热伸长之和：

```
Y_s[k] = M_s[k] + S · E_s(k)
```

对某个候选强度 `S`，扣除热胀后的机械伸长曲线为 `M_s[k;S] = Y_s[k] − S·E_s(k)`，
其峰峰值

```
PP_s(S) = max_k M_s[k;S] − min_k M_s[k;S]
```

是 `S` 的**凸分段线性函数**（max of affine − min of affine）。因此：

- `PP_max` 在可行强度区间的**端点**取得：`max(PP(S_lo), PP(S_hi))`；
- `PP_min` 由 80 轮三分（凸函数）搜索定位，区间宽度收敛到 ~1e-11，
  并跟踪所有求值点；数值误差远小于 1e-7。

### C2. 测温记录与矛盾判定

每笔测温记录给出相位序号 `k_j` 与温升闭区间 `[lo_j, hi_j]`，约束

```
lo_j ≤ S · T₁(1/4, k_j) ≤ hi_j
```

对 `T₁(1/4,k_j)>0` 等价于 `S ∈ [lo_j/t_j, hi_j/t_j]`。把全部记录区间与
强度窗口 `[0.8,1.2]` 求交，得到可行强度区间 `F=[S_lo,S_hi]`：

- 交集非空 → 对每个标距段在 `F` 上求 `PP_min/PP_max` 并返回；
- 交集为空（含某记录在零温处要求 `0∉[lo,hi]`）→ 整批返回
  `ok:false, code:"temperature_conflict"`，并给出冲突记录序号、相位、区间；
  这是一个**求解结果**（HTTP 200，JSON 体内 `ok:false`），不是请求格式错误；
- 无测温记录时 `F=[0.8,1.2]`。

闭区间按数学闭区间处理；仅用 1e-9（强度单位）的数值松弛吸收浮点/谱截断误差，
不影响任何有物理间隔的矛盾判定与 1e-7 输出精度。

### C3. 题给样例的验证结果

输入 `period=0.1, on_time=0.03`，**全条标距**（端点 `0,1`）的 2000 个读数
全为零，无测温记录：

| 项目 | 题给要求 | 本库结果 |
|---|---|---|
| 机械 PP 最小值 | `0.00361490`，端点误差 ≤ 1e-7 | `0.003614902126752…`（S=0.8） |
| 机械 PP 最大值 | `0.00542235`，端点误差 ≤ 1e-7 | `0.005422353190127…`（S=1.2） |

独立 Python 谱原型（`tools/correction_crosscheck.py`，2000 模态）给出
全条积分峰峰值 `PP_I=0.004518627658439…`，恰有
`0.8·PP_I=0.003614902127…`、`1.2·PP_I=0.005422353190…`，与 C++ 一致到
~1e-12；相对题给 8 位小数值的偏差仅 2.1e-9 / 3.2e-9。

另用自洽合成数据（`test/correction_example.json`，两段标距 + 4 笔
`[0.95t,1.05t]` 记录，真值 S=1）对照独立 Python 优化器，两段
`pp_min/pp_max` 全部吻合到 ≤ 3e-12。

满批（32 段 × 2000 读数 + 32 笔记录）单核 CPU 时间约 **0.03–0.05 s**
（预算 1 s，余量 20 倍以上）。

### C4. HTTP 修正端点

主端点 `POST /api/v1/correction`；兼容别名路径：

`/api/v1/correct`、`/api/v1/thermal-correction`、`/api/v1/thermal_correction`、
`/api/v1/thermal-expansion-correction`、`/api/v1/expansion-correction`、
`/api/v1/expansion`、`/api/v1/expand`、`/api/v1/elongation-correction`、
`/api/v1/thermal-expansion`、`/api/correction`、`/api/correct`、
`/correction`、`/correct`、`/expand`。

**形状自动识别**：把修正请求直接 POST 到原批算端点 `/api/v1/batch`
（或根路径 `/`）也会按顶层 `segments` 自动路由到修正求解。

请求体（标准形态，文件见 `test/correction_canonical.json`）：

```json
{
  "period": 0.1,
  "on_time": 0.03,
  "segments": [
    {
      "x0": 0.0,
      "x1": 1.0,
      "readings": [0.0, 0.0, "... 共 2000 个 ..."]
    }
  ],
  "temperature_records": [
    {"phase_index": 809, "rise_low": 0.0090, "rise_high": 0.0095}
  ]
}
```

字段约束与兼容别名：

| 字段 | 类型 | 约束 | 兼容别名 / 形态 |
|---|---|---|---|
| `period` | number | 有限正（核心不设上限；服务常用域 0.01–1） | `period_s`/`period_seconds`/`cycle`/`T` |
| `on_time` | number | `0 < on_time < period` | `on_time_s`/`ton`/`pulse_width`/`pulse_duration`/`on`/`t_on`/`on_duration` 等 |
| `segments` | array | 1–32 段 | `gauges`/`gauge_segments`/`gauge_lengths`/`strain_gauges`/`sections` 等 |
| `segments[i].x0/x1` | number | 归一化坐标 ∈ [0,1]，顺序内部自动排序；缺省 `[0,1]` | `start_x/end_x`、`left_x/right_x`、`position_start/position_end`、`a/b`、`left/right`；或 `"positions":[x0,x1]`、`"endpoints":[...]` |
| `segments[i].readings` | number[2000] | 每个相位一个总伸长，全部有限；长度须等于 `phase_count`（默认 2000） | `elongations`/`total_elongation`/`total_extension`/`displacements`/`measurements`/`values`/`samples`/`camera_readings`/`delta_l`/`dl`/`y` |
| `temperature_records` | array | 0–32 笔，可省略 | `temp_records`/`temperature_measurements`/`thermal_records`/`probe_records`/`records` 等 |
| 记录 `phase_index` | int | 0–1999 | `phase_idx`/`phase`/`index`/`sample_index`/`k`/`phase_number` |
| 记录区间 | 2×number | `low ≤ high` | 标量 `rise_low/rise_high`（`low/high`、`lower/upper`、`min/max`、`temp_low/temp_high` 等）；或 `"interval":[lo,hi]` / `{"low":..,"high":..}`，键名 `range`/`bounds` 同义 |

请求还接受：

- 包装对象 `{"correction": { ...上面的请求... }}`（别名 `correction_request`/
  `request`/`payload`）；
- 多请求批处理 `{"corrections": [req1, req2, ...最多 32 个]}`（别名
  `correction_requests`/`requests`/`tasks`），响应为
  `{"ok":true,"count":n,"corrections":[<每个请求的完整响应>]}`；
- 单段对象直接作为请求根（即根就是一个 segment 加 period/on_time 的标准形态）。

非法 JSON / 字段缺失 / 计数超限 / 读数长度不符 / 区间倒置等返回
`HTTP 400` 与 `{"ok":false,"error":"...","code":"invalid_request"}`。
请求体上限 16 MiB（满批 32×2000 读数约 1–2 MB）。

成功响应（题给样例，数值全精度 `%.17g`）：

```json
{
  "ok": true,
  "service": "thermal-batch",
  "api": "thermal-expansion-correction",
  "version": "1.1.0",
  "phase_count": 2000,
  "period": 0.1,
  "on_time": 0.03,
  "strength_bounds": [0.8, 1.2],
  "feasible_strength": {"min": 0.8, "max": 1.2},
  "feasible_strength_range": [0.8, 1.2],
  "feasible_strength_min": 0.8,
  "feasible_strength_max": 1.2,
  "temperature_record_count": 0,
  "temperature_records_consistent": true,
  "contradiction": false,
  "segment_count": 1,
  "count": 1,
  "solve_cpu_seconds": 0.002,
  "segments": [
    {
      "index": 0,
      "ok": true,
      "x0": 0, "x1": 1, "gauge_length": 1,
      "peak_to_peak_min": 0.003614902126751569,
      "peak_to_peak_max": 0.0054223531901273535,
      "pp_min": 0.003614902126751569,
      "pp_max": 0.0054223531901273535,
      "mechanical_pp_min": 0.003614902126751569,
      "mechanical_pp_max": 0.0054223531901273535,
      "strength_at_min": 0.8,
      "strength_at_max": 1.2
    }
  ],
  "results": [ { "与 segments[0] 相同的对象" } ]
}
```

每个段对象同时给出多组同义字段名（`peak_to_peak_min/max`、`pp_min/pp_max`、
`min_peak_to_peak/max_peak_to_peak`、`mechanical_pp_min/max`、
`min_mechanical_peak_to_peak/...`）以及达到极值的强度
`strength_at_min/strength_at_max`（同义 `strength_at_pp_min/max`），便于台架
与不同校验脚本直接取数。

测温矛盾响应（HTTP 200）：

```json
{
  "ok": false,
  "api": "thermal-expansion-correction",
  "code": "temperature_conflict",
  "contradiction": true,
  "temperature_records_consistent": false,
  "error": "temperature measurement contradiction: no heat-source strength in [0.8, 1.2] satisfies all 1 ... record #0 (phase index 809, closed rise interval [0.0001, 0.0002]) ...",
  "conflicting_record": {"index": 0, "phase_index": 809,
                         "rise_low": 0.0001, "rise_high": 0.0002},
  "feasible_strength": null,
  "feasible_strength_range": null,
  "segments": [],
  "results": []
}
```

### C5. 命令行

```bash
make all
# 题给 canonical（文件含 2000 个零读数）
./build/thermal-batch correct test/correction_canonical.json
cat test/correction_canonical.json | ./build/thermal-batch correct
# 自洽多段 + 测温记录示例 / 矛盾示例
./build/thermal-batch correct test/correction_example.json
./build/thermal-batch correct test/correction_conflict.json
# 端到端校验（单元测试 + Python 独立交叉验证 + 样例断言 + 链接示例）
bash scripts/verify_correction.sh
python3 -I tools/correction_crosscheck.py
```

`correct` 成功（含测温矛盾这种域结果）输出与 HTTP 相同的 JSON 到 stdout 并以
退出码 0 结束；请求格式错误向 stderr 输出错误并以退出码 1 结束。

### C6. 供台架链接的 C++ / C 库

C++ 台架程序：

```cpp
#include <thermal_batch/thermal_correction.hpp>
using namespace thermalbatch;

CorrectionRequest req;
req.period = 0.1;
req.on_time = 0.03;
GaugeSegment seg;
seg.x0 = 0.0; seg.x1 = 1.0;
seg.readings.assign(2000, 0.0);          // 相机一轮总伸长
req.segments.push_back(seg);
// req.temperature_records.push_back({809, 0.0090, 0.0095});  // 可选

CorrectionResult r = solve_correction(req);
if (r.contradiction) { /* r.code == "temperature_conflict", r.error */ }
for (const SegmentCorrection& s : r.segments) {
    // s.pp_min / s.pp_max —— 扣除热胀后机械峰峰值的可达 min/max
}
```

编译链接（与批算库同一个静态/共享库，新符号已包含）：

```bash
g++ -std=c++17 -O2 -Iinclude examples/correction_example.cpp \
    build/libthermal_batch.a -lpthread -o correction_example
./build/correction_example
```

也可调用底层曲线函数自行研究：
`gauge_thermal_curve(P,w,x0,x1,...)` 返回单位强度标距热伸长曲线 `E_s[k]`；
`quarter_point_curve(P,w,...)` 返回 `T₁(1/4,k)`。

C 台架使用 `include/thermal_batch/thermal_correction_c.h` 的不透明句柄
`tb_correction_solve / tb_correction_segment / tb_correction_status /
tb_correction_destroy`，完整示例 `examples/correction_c_link.c`
（`make build/correction_c_link`）。CMake 目标 `correction_example` 与
`correction_c_link`、CTest 用例 `thermal_correction` 均已配置。

---

## 第二部分 · 温度批算 API（原有功能，保持不变）

### 1. 物理模型与采样约定

条长与热扩散率均归一为 1，`x ∈ [0,1]`，两端温升恒为 0：

```
∂T/∂t = ∂²T/∂x² + q(x,t)
T(0,t) = T(1,t) = 0
```

- 每个周期 `P`（秒，按归一化时间直接使用给定数值，范围 0.01～1）从相位 0 起通电；
  通电时长 `w`（`0 < w < P`）内，仅中间五分之一 `x ∈ [0.4, 0.6]` 有强度为 1
  的均匀热源；断电期间无热源。
- 台架从相位 0 起等距采样共 **2000** 个相位：第 `k` 个采样点对应
  `phase = k/2000`、时刻 `t_k = k·P/2000`，`k = 0..1999`。
- 温度场进入周期稳态后，在探头位置 `x = 1/4 = 0.25` 取 2000 个采样值：
  - `max_rise`：最高采样温升；
  - 禁采段：满足 `T(0.25, k) ≥ limit` 的连续采样索引闭区间 `[start_index, end_index]`
    （索引即相位序号，相位值 = 索引 / 2000）；
  - 跨越周期边界（同时包含末尾与开头采样）的区间**拆成两条**列出：
    相位顺序下先是 `[0, e]` 头段，后是 `[s, 1999]` 尾段。

**求解方法**：正弦特征函数展开 `T = Σ aₙ(t) sin(nπx)`，特征值 `λₙ=(nπ)²`，
中间五分之一均匀热源的投影为

```
Qₙ = 4·sin(nπ/2)·sin(nπ/10)/(nπ)   （偶数 n 因热源关于 x=1/2 对称而为 0）
```

由周期条件 `aₙ(P)=aₙ(0)` 得稳态初值系数的解析解，再在每个采样时刻用精确分段
解与指数递推求值（默认 600 个模态，绝对精度 ~1e-10）。无时间步进、无迭代收敛
问题；32 组满批单核 CPU 耗时约 **0.02 秒**（预算 1 秒）。热胀修正核心复用同一
系数与递推，仅增加标距积分权重与一维极值优化。

### 题给样例的验证结果

输入 `period=0.1, on_time=0.03, limit=0.009`：

| 项目 | 题给/要求 | 本库结果 |
|---|---|---|
| 最高采样温升 | `0.00932865`，误差 ≤ 1e-5 | `0.009328649486259…`（采样 #809，相位 0.4045） |
| 禁采段 | `671～1006`，端点各允许 ±2 相位 | 恰为 `[671, 1006]` |

独立的显式有限差分时间推进（`tools/fd_crosscheck.py`，控制体积分源、30 个周期
进入稳态）给出峰值 `0.00932913`@#808、禁采段同样为 `[671,1006]`，与谱解一致。

## 2. Docker Compose 启动服务（两套 API）

```bash
docker compose up --build
# 服务监听宿主机 8080（可用 TB_HTTP_PORT 改宿主端口）
# 温度批算：
curl -s -X POST http://localhost:8080/api/v1/batch \
  -H 'Content-Type: application/json' \
  -d @test/example_request.json
# 热胀修正题给样例（容器内自带 /usr/share/thermal-batch/correction_canonical.json）：
curl -s -X POST http://localhost:8080/api/v1/correction \
  -H 'Content-Type: application/json' \
  -d @test/correction_canonical.json
```

也可以直接 `docker build -t thermal-batch . && docker run --rm -p 8080:8080 thermal-batch`。
容器内二进制为静态链接，镜像基于 `debian:bookworm-slim`；构建时会运行
`test_solver`（37 项）与 `test_correction`（87 项）两套测试，测试失败则镜像
构建失败。Compose 带 `/healthz` 健康检查（使用二进制内置 `check` 子命令，
无需 curl），并把容器 CPU 上限设为 1 核。浏览器打开
`http://localhost:8080/` 有内置试算页面，含“温度批算 / 热胀修正”两个面板，
修正面板可一键填入题给 2000 零读数样例。

## 3. HTTP 温度批算 API

### `POST /api/v1/batch`（主端点）

兼容别名路径：`POST /api/batch`、`POST /batch`、`POST /solve`、
`POST /api/v1/solve`、`POST /api/v1` 以及根路径 `POST /`。
`GET /healthz` 为健康检查；`GET /` 为试算页面；`GET /api`（或 `/api/v1`、
`/help`）返回端点清单与 schema。

请求体（标准形态）：

```json
{
  "groups": [
    {"period": 0.1, "on_time": 0.03, "limit": 0.009},
    {"period": 0.05, "on_time": 0.012, "limit": 0.004}
  ]
}
```

每组字段：

| 字段 | 类型 | 约束 | 含义 |
|---|---|---|---|
| `period` | number | 0.01 ≤ P ≤ 1（HTTP/CLI 契约） | 周期 |
| `on_time` | number | > 0 且严格 `< period` | 通电时长 |
| `limit` | number | > 0 | 温升上限，达到即禁采 |
| `probe_x` | number | 可选，(0,1)，默认 0.25 | 探头位置（台架固定 1/4） |
| `mode_count` | number | 可选，默认 600 | 求解模态数（一般无需修改） |

请求还接受两种简化形态：顶层直接是组数组 `[ {...}, ... ]`；或单个组对象
`{"period":...,"on_time":...,"limit":...}`。字段名兼容常见别名
（`period_s`/`cycle`/`T`、`on_time_s`/`ton`/`pulse_width`/`on_duration`、
`threshold`/`temp_limit` 等）。每组最多 32 个；非法请求返回 `HTTP 400` 与
`{"ok":false,"error":"...","code":"invalid_request"}`。

响应（节选）：

```json
{
  "ok": true,
  "service": "thermal-batch",
  "version": "1.1.0",
  "phase_count": 2000,
  "probe_x": 0.25,
  "count": 1,
  "solve_cpu_seconds": 0.0013,
  "groups": [
    {
      "index": 0,
      "period": 0.1,
      "on_time": 0.03,
      "limit": 0.009,
      "probe_x": 0.25,
      "ok": true,
      "max_rise": 0.009328649486259184,
      "max_temperature_rise": 0.009328649486259184,
      "peak_rise": 0.009328649486259184,
      "max_index": 809,
      "max_phase": 0.4045,
      "forbidden_segments": [
        {"start_index": 671, "end_index": 1006,
         "start_phase": 0.3355, "end_phase": 0.503}
      ],
      "segments": [[671, 1006]],
      "segment_count": 1
    }
  ]
}
```

- `max_rise`（及同义 `max_temperature_rise`/`peak_rise`）：2000 个采样相位中
  探头处的最高温升，双精度全精度输出；
- `max_index` / `max_phase`：峰值所在采样序号与相位（并列取第一个）；
- `forbidden_segments`：禁采段对象数组，索引为**闭区间**采样序号；
- `segments`：同一结果的 `[[start, end], ...]` 简表；
- 跨周期段已拆分，例如某 32 组实测出现 `segments: [[0, 32], [124, 1999]]`
  （循环意义上 `[124..1999]` 与 `[0..32]` 相连的跨边界区间）。

> 注：修正端点的响应数组也叫 `segments`，但元素是**标距段修正结果**
> （含 `pp_min/pp_max`），与批算响应里的禁采索引简表 `segments` 语义不同；
> 两者分属 `/api/v1/batch` 与 `/api/v1/correction` 两个端点。

### curl 示例

```bash
# 题给批算样例
curl -s -X POST http://localhost:8080/api/v1/batch \
  -H 'Content-Type: application/json' \
  -d @test/example_request.json

# 题给热胀修正样例（2000 零读数）
curl -s -X POST http://localhost:8080/api/v1/correction \
  -H 'Content-Type: application/json' \
  -d @test/correction_canonical.json

# 32 组批量（请求文件可用 scripts 或任意 JSON 生成）
curl -s -X POST http://localhost:8080/api/v1/batch \
  -H 'Content-Type: application/json' -d @batch32.json
```

## 4. 命令行（不启动服务也可批算/修正）

```bash
make all            # 构建 build/thermal-batch、静态/共享库、全部测试与示例
./build/thermal-batch solve test/example_request.json   # 文件或 stdin
echo '{"groups":[{"period":0.1,"on_time":0.03,"limit":0.009}]}' \
  | ./build/thermal-batch solve
./build/thermal-batch correct test/correction_canonical.json
./build/thermal-batch selftest   # 批算样例 + 修正 canonical + 矛盾 + 32 段性能
./build/thermal-batch bench 32   # 32 组确定性参数计时
./build/thermal-batch serve --host 0.0.0.0 --port 8080
./build/thermal-batch check http://127.0.0.1:8080/healthz
```

`solve`/`correct` 成功时把与 HTTP 相同的 JSON 响应写到 stdout；参数错误时向
stderr 输出错误并以退出码 1 结束（修正的测温矛盾是域结果，退出码 0、体内
`ok:false`），便于台架脚本/CI 调用。

## 5. 供台架程序链接的 C++ / C 求解库

### 方式 A：Makefile 产物

```bash
make lib     # 生成 build/libthermal_batch.a 与 build/libthermal_batch.so
```

批算台架程序：

```cpp
#include <thermal_batch/thermal_batch.hpp>
using namespace thermalbatch;

std::vector<GroupRequest> batch = {
    {0.10, 0.03, 0.009},   // period, on_time, limit（probe_x 默认 0.25）
    /* ... 最多 32 组 ... */
};
BatchResult r = solve_batch(batch);
for (const GroupResult& g : r.groups) {
    if (!g.ok) { /* g.error */ }
    // g.max_rise, g.max_index, g.forbidden[].start_index/end_index
}
```

热胀修正台架程序见第一部分 C6（`thermal_correction.hpp` /
`examples/correction_example.cpp`）。编译链接：

```bash
g++ -std=c++17 -O2 -I/workspace/include bench.cpp \
    -L/workspace/build -lthermal_batch -lpthread -o bench
# 或静态链接：
g++ -std=c++17 -O2 -I/workspace/include bench.cpp \
    /workspace/build/libthermal_batch.a -lpthread -o bench
```

完整示例：`examples/link_example.cpp`（批算，`make` 构建
`build/bench_link_example`）、`examples/correction_example.cpp`（修正，
`build/correction_example`）。

### 方式 B：CMake

```bash
cmake -S . -B build-cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build-cmake -j
ctest --test-dir build-cmake     # test_solver + test_correction
cmake --install build-cmake      # 安装四个头文件与库
```

之后台架工程中 `find_package(thermal_batch)` 或直接
`target_link_libraries(bench PRIVATE thermal_batch)`。

### 方式 C：C ABI

- 批算：`include/thermal_batch/thermal_batch_c.h` 的
  `tb_batch_create / tb_batch_max_rise / tb_batch_segment ...`，
  示例 `examples/c_link_example.c`；
- 修正：`include/thermal_batch/thermal_correction_c.h` 的
  `tb_correction_solve / tb_correction_segment / tb_correction_status ...`，
  示例 `examples/correction_c_link.c`。

链接静态库时 C 程序需额外 `-lstdc++ -lm`（库实现为 C++）。

## 6. 构建、测试与验证

```bash
make all            # 库（静态+共享）、服务、两套测试、四个示例
make test           # 37 项批算断言 + 87 项修正断言
make selftest       # 服务二进制内置自检（含修正 canonical/矛盾/32 段）
bash scripts/verify_example.sh      # 原端到端样例 + 容差断言 + 32 组预算
bash scripts/verify_correction.sh   # 修正端到端：单测 + Python 交叉验证 +
                                    #   canonical 1e-7 断言 + 矛盾 + 自洽样例
python3 -I tools/fd_crosscheck.py          # 独立 FD 时间推进交叉验证 (~1.5 s)
python3 -I tools/correction_crosscheck.py  # 独立谱模型核对修正 canonical
```

性能参考（本机 12 核 x86_64，g++ 12 `-O2`，单线程）：

- 批算单组 2000 相位 × 600 模态：约 0.6～1.3 ms；满批 32 组
  `solve_cpu_seconds ≈ 0.02 s`（要求 ≤ 1 s）；
- 修正单请求 1 段：约 2～5 ms；**满批 32 段 + 32 记录**（1200 模态 +
  每段 80 轮三分极值）：`solve_cpu_seconds ≈ 0.03～0.05 s`（要求 ≤ 1 s，
  余量约 20 倍）；
- HTTP 请求端到端（含 JSON 解析/序列化、网络）同量级。

## 7. 目录结构

```
include/thermal_batch/
  thermal_batch.hpp         # 温度批算 C++17 API（台架链接面）
  thermal_batch_c.h         # 批算 C ABI
  thermal_correction.hpp    # 热胀修正 C++17 API（本次新增）
  thermal_correction_c.h    # 热胀修正 C ABI（本次新增）
src/
  thermal_batch.cpp         # 谱方法周期稳态求解核心 + 批算 C ABI
  thermal_correction.cpp    # 热胀积分/测温可行性/PP 极值核心 + 修正 C ABI（新增）
  minjson.hpp               # 零依赖 JSON 解析/序列化
  app.cpp                   # HTTP 服务 + CLI（serve/solve/correct/selftest/bench/check）
test/
  test_solver.cpp           # 批算 37 项断言
  test_correction.cpp       # 修正 87 项断言（新增）
  example_request.json      # 批算题给样例
  correction_canonical.json # 修正题给 canonical（2000 零读数，新增）
  correction_example.json   # 两段 + 4 笔记录的自洽示例（新增）
  correction_conflict.json  # 测温矛盾示例（新增）
examples/
  link_example.cpp          # 批算 C++ 链接示例
  c_link_example.c          # 批算 C ABI 示例
  correction_example.cpp    # 修正 C++ 链接示例（新增）
  correction_c_link.c       # 修正 C ABI 示例（新增）
tools/
  fd_crosscheck.py          # 独立有限差分交叉验证
  correction_crosscheck.py  # 修正独立谱交叉验证（新增）
scripts/
  verify_example.sh         # 批算端到端验证
  verify_correction.sh      # 修正端到端验证（新增）
Dockerfile  docker-compose.yml  .dockerignore  Makefile  CMakeLists.txt
```

## 8. 实现约定与边界说明

- 时间量按题设“条长和热扩散率均归一为 1”直接使用输入秒数作为归一化时间；
  题给批算样例与修正 canonical 的精确命中验证了该映射。
- 批算禁采判定为采样温升 `T ≥ limit`（数值容差 ~1e-12 量级，远小于求解误差）；
  闭区间端点即首个/末个达到上限的采样序号。
- 修正 API 的强度窗口固定为题设 `[0.8, 1.2]`，同一请求（同一试件整轮）的
  全部标距段与全部测温记录共用一个 `S`；段位置为归一化坐标，内部按从小到大
  排序，`x0>x1` 等价于交换。
- 热伸长严格按题设取“标距内温升的空间积分”（线膨胀系数 = 1），坐标与模型
  同在归一化 `[0,1]` 上；未引入额外长度/系数因子——canonical 数值反解出的
  `PP_I=0.004518627658439` 与题给区间端点的 0.8/1.2 比例严格自洽。
- 峰峰值极值：`PP(S)` 为凸分段线性函数，最大值取可行区间端点（已用独立
  网格/随机用例验证），最小值用 80 轮三分搜索并跟踪最优求值点；对纯热读数
  `Y=S₀·E` 这类内部最优点能恢复 `pp_min≈0`、`S≈S₀`。
- 测温矛盾为整批域结果：HTTP 状态 200、`ok:false`、`code:"temperature_conflict"`，
  不返回任何段结果；请求本身非法（缺字段、超 32、读数数不为 2000 等）才是
  HTTP 400 / `code:"invalid_request"`。
- 批算 HTTP/CLI 强制周期窗口 `[0.01,1]`、`on_time∈(0,P)`、`limit>0`；修正
  核心只要求 `P>0`、`0<w<P` 与位置/读数有限，便于台架库层面做更宽的研究。
- 服务为每连接一线程的轻量 HTTP/1.1 实现，求解本身单线程、无共享可变状态；
  无任何第三方运行时依赖，静态镜像可在无工具链的 debian-slim 上运行。
