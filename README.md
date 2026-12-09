# 热条周期脉冲试验 · 批算求解库与试算服务

面向热条周期脉冲试验台架的批算 API：一次提交最多 **32 组**周期参数，
按一维热方程计算温度场的**周期稳态**，逐组返回距左端 **1/4** 处的
**最高采样温升**与全部**禁采相位段**。交付物包括：

- `include/thermal_batch/thermal_batch.hpp` —— C++17 求解库 API（台架程序直接链接）；
- `include/thermal_batch/thermal_batch_c.h` —— 等价 C ABI；
- `src/thermal_batch.cpp` —— 无依赖的谱方法求解核心；
- `src/app.cpp` + `src/minjson.hpp` —— 零第三方依赖的 HTTP 批算服务与命令行；
- `Dockerfile` + `docker-compose.yml` —— `docker compose up --build` 一键启动试算服务；
- `test/`、`examples/`、`tools/fd_crosscheck.py`、`scripts/verify_example.sh` —— 测试与独立交叉验证。

## 1. 物理模型与采样约定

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
问题；32 组满批单核 CPU 耗时约 **0.02 秒**（预算 1 秒）。

### 题给样例的验证结果

输入 `period=0.1, on_time=0.03, limit=0.009`：

| 项目 | 题给/要求 | 本库结果 |
|---|---|---|
| 最高采样温升 | `0.00932865`，误差 ≤ 1e-5 | `0.009328649486259…`（采样 #809，相位 0.4045） |
| 禁采段 | `671～1006`，端点各允许 ±2 相位 | 恰为 `[671, 1006]` |

独立的显式有限差分时间推进（`tools/fd_crosscheck.py`，控制体积分源、30 个周期
进入稳态）给出峰值 `0.00932913`@#808、禁采段同样为 `[671,1006]`，与谱解一致。

## 2. Docker Compose 启动试算服务

```bash
docker compose up --build
# 服务监听宿主机 8080（可用 TB_HTTP_PORT 改宿主端口）
curl -s -X POST http://localhost:8080/api/v1/batch \
  -H 'Content-Type: application/json' \
  -d @test/example_request.json
```

也可以直接 `docker build -t thermal-batch . && docker run --rm -p 8080:8080 thermal-batch`。
容器内二进制为静态链接，镜像基于 `debian:bookworm-slim`；Compose 带
`/healthz` 健康检查（使用二进制内置 `check` 子命令，无需 curl），并把容器
CPU 上限设为 1 核。浏览器打开 `http://localhost:8080/` 有内置试算页面。

## 3. HTTP 批算 API

### `POST /api/v1/batch`（主端点）

兼容别名路径：`POST /api/batch`、`POST /batch`、`POST /solve`、
`POST /api/v1/solve`、`POST /api/v1` 以及根路径 `POST /`。
`GET /healthz` 为健康检查；`GET /` 为试算页面。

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
| `period` | number | 0.01 ≤ P ≤ 1（秒） | 周期 |
| `on_time` | number | > 0 且严格 `< period` | 通电时长 |
| `limit` | number | > 0 | 温升上限，达到即禁采 |
| `probe_x` | number | 可选，(0,1)，默认 0.25 | 探头位置（台架固定 1/4） |
| `mode_count` | number | 可选，默认 600 | 求解模态数（一般无需修改） |

请求还接受两种简化形态：顶层直接是组数组 `[ {...}, ... ]`；或单个组对象
`{"period":...,"on_time":...,"limit":...}`。字段名兼容常见别名
（`period_s`/`cycle`/`T`、`on_time_s`/`ton`/`pulse_width`/`on_duration`、
`threshold`/`temp_limit` 等）。每组最多 32 个；非法请求返回 `HTTP 400` 与
`{"ok":false,"error":"...","code":"invalid_request"}`。

响应（节选，完整字段见下）：

```json
{
  "ok": true,
  "service": "thermal-batch",
  "version": "1.0.0",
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
- `segments`：同一结果的 `[[start, end], ...]` 简表，便于直接断言；
- 跨周期段已拆分，例如某 32 组实测出现 `segments: [[0, 32], [124, 1999]]`
  （循环意义上是 `[124..1999]` 与 `[0..32]` 相连的一个跨边界区间）。

### curl 示例

```bash
# 题给样例
curl -s -X POST http://localhost:8080/api/v1/batch \
  -H 'Content-Type: application/json' \
  -d '{"groups":[{"period":0.1,"on_time":0.03,"limit":0.009}]}'

# 32 组批量（请求文件可用 scripts 或任意 JSON 生成）
curl -s -X POST http://localhost:8080/api/v1/batch \
  -H 'Content-Type: application/json' -d @batch32.json
```

## 4. 命令行（不启动服务也可批算）

```bash
make            # 构建 build/thermal-batch 与静态库
./build/thermal-batch solve test/example_request.json   # 文件或 stdin
echo '{"groups":[{"period":0.1,"on_time":0.03,"limit":0.009}]}' \
  | ./build/thermal-batch solve
./build/thermal-batch selftest   # 内置样例断言 + 32 组性能检查
./build/thermal-batch bench 32    # 32 组确定性参数计时
./build/thermal-batch serve --host 0.0.0.0 --port 8080
./build/thermal-batch check http://127.0.0.1:8080/healthz
```

`solve` 成功时把与 HTTP 相同的 JSON 响应写到 stdout；参数错误时向 stderr 输出
错误并以退出码 1 结束，便于台架脚本/CI 调用。

## 5. 供台架程序链接的 C++ 求解库

### 方式 A：Makefile 产物

```bash
make lib                 # 生成 build/libthermal_batch.a 与 build/libthermal_batch.so
```

台架程序：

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

编译链接：

```bash
g++ -std=c++17 -O2 -I/workspace/include bench.cpp \
    -L/workspace/build -lthermal_batch -lpthread -o bench
# 或静态链接：
g++ -std=c++17 -O2 -I/workspace/include bench.cpp \
    /workspace/build/libthermal_batch.a -lpthread -o bench
```

完整示例见 `examples/link_example.cpp`（`make` 会构建 `build/bench_link_example`）。

### 方式 B：CMake

```bash
cmake -S . -B build-cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build-cmake -j
ctest --test-dir build-cmake          # 运行 test_solver
cmake --install build-cmake           # 安装头文件与库到 CMAKE_INSTALL_PREFIX
```

之后台架工程中 `find_package(thermal_batch)` 或直接
`target_link_libraries(bench PRIVATE thermal_batch)`。

### 方式 C：C ABI

C 台架或其他语言（ctypes 等）可使用 `include/thermal_batch/thermal_batch_c.h`
的不透明句柄接口 `tb_batch_create / tb_batch_max_rise / tb_batch_segment ...`，
示例见 `examples/c_link_example.c`（`make` 构建 `build/c_link_example`，
链接静态库时需额外 `-lstdc++ -lm`）。

## 6. 构建、测试与验证

```bash
make all            # 库（静态+共享）、服务、测试、C/C++ 示例
make test           # 37 项断言（题给样例、C ABI、校验、32 组性能、物理上界）
make selftest       # 服务二进制内置自检
bash scripts/verify_example.sh                 # 端到端样例 + 容差断言
python3 -I tools/fd_crosscheck.py              # 独立 FD 交叉验证（约 1.5 s）
```

性能参考（本机 12 核 x86_64，g++ 12 `-O2`，单线程）：

- 单组 2000 相位 × 600 模态：约 0.6～1.3 ms；
- 满批 32 组：`solve_cpu_seconds ≈ 0.02 s`（要求 ≤ 1 s 单核 CPU 时间，余量约 50 倍）；
- HTTP 32 组请求端到端（含 JSON 解析/序列化、网络）约 0.02 s。

## 7. 目录结构

```
include/thermal_batch/
  thermal_batch.hpp      # C++17 库 API（台架链接面）
  thermal_batch_c.h      # C ABI
src/
  thermal_batch.cpp      # 谱方法周期稳态求解核心（C++ 与 C ABI 实现）
  minjson.hpp            # 零依赖 JSON 解析/序列化
  app.cpp                # HTTP 服务 + CLI（serve/solve/selftest/bench/check）
test/
  test_solver.cpp        # 37 项断言测试
  example_request.json   # 题给样例请求
examples/
  link_example.cpp       # C++ 链接示例
  c_link_example.c       # C ABI 链接示例
tools/fd_crosscheck.py   # 独立有限差分交叉验证
scripts/verify_example.sh
Dockerfile  docker-compose.yml  .dockerignore  Makefile  CMakeLists.txt
```

## 8. 实现约定与边界说明

- 时间量按题设“条长和热扩散率均归一为 1”直接使用输入秒数作为归一化时间；
  题给样例的精确命中验证了该映射。
- 禁采判定为采样温升 `T ≥ limit`（数值容差 ~1e-12 量级，远小于求解误差）；
  闭区间端点即首个/末个达到上限的采样序号。
- 周期窗口 `[0.01, 1]`、`on_time ∈ (0, period)`、`limit > 0` 由 HTTP/CLI 与
  `validate_request` 强制；底层 `solve_group` 仅要求 `period>0`、`0<on_time<period`，
  便于台架程序在库层面做更宽的参数研究。
- 服务为每连接一线程的轻量 HTTP/1.1 实现，求解本身单线程、无共享可变状态，
  16 并发请求结果全部一致；无任何第三方运行时依赖。
