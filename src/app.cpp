/*
 * app.cpp — thermal-batch trial service + command line front end.
 *
 * Subcommands:
 *   thermal-batch serve [--host 0.0.0.0] [--port 8080]
 *       Start the HTTP batch API (env TB_PORT / PORT also set the port).
 *   thermal-batch solve [request.json]
 *       Solve one batch request from a file (default: stdin) and print the
 *       JSON response to stdout.
 *   thermal-batch selftest
 *       Built-in checks against the worked example + a 32-group timing run.
 *   thermal-batch bench [group_count]
 *       Time a full batch of deterministic in-range groups.
 *   thermal-batch check <url>
 *       Minimal HTTP health probe (used by the Docker healthcheck).
 *   thermal-batch --version
 */
#include "thermal_batch/thermal_batch.hpp"
#include "thermal_batch/thermal_batch_c.h"
#include "minjson.hpp"

#include <arpa/inet.h>
#include <netinet/in.h>
#include <sys/socket.h>
#include <sys/types.h>
#include <unistd.h>

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace thermalbatch;
using minjson::Value;

namespace {

/* ----------------------- request parsing ------------------------------ */

struct ParsedRequest {
    bool ok = false;
    std::string error;
    std::vector<GroupRequest> groups;
};

double field_number(const Value& obj,
                    std::initializer_list<const char*> keys,
                    bool& present) {
    for (const char* k : keys) {
        if (const Value* v = obj.find(k)) {
            present = true;
            return v->as_number();
        }
    }
    present = false;
    return 0.0;
}

ParsedRequest extract_groups(const Value& root) {
    ParsedRequest out;
    const Value* arr = nullptr;
    // Owned wrapper for the "single group object" request shape.  It must
    // live at function scope: `arr` points into it and is used after the
    // branch that fills it.
    Value single_wrapper(Value::Array);

    if (root.is(Value::Array)) {
        arr = &root;
    } else if (root.is(Value::Object)) {
        if (const Value* g = root.find("groups")) {
            if (!g->is(Value::Array)) {
                out.error = "field \"groups\" must be a JSON array";
                return out;
            }
            arr = g;
        } else if (root.find_any({"period", "period_s", "period_seconds",
                                 "cycle", "cycle_period", "T"})) {
            // A single group object was posted directly.
            single_wrapper.array.push_back(root);
            arr = &single_wrapper;
        } else {
            out.error = "request must contain a \"groups\" array (or a single "
                        "group object with period/on_time/limit)";
            return out;
        }
    } else {
        out.error = "request body must be a JSON object or array";
        return out;
    }

    if (arr->array.empty()) {
        out.error = "\"groups\" must contain between 1 and 32 groups";
        return out;
    }
    if (arr->array.size() > static_cast<size_t>(kMaxGroups)) {
        out.error = "at most 32 groups per batch (got " +
                    std::to_string(arr->array.size()) + ")";
        return out;
    }

    out.groups.reserve(arr->array.size());
    for (size_t i = 0; i < arr->array.size(); ++i) {
        const Value& item = arr->array[i];
        if (!item.is(Value::Object)) {
            out.error = "group " + std::to_string(i) + " must be a JSON object";
            return out;
        }
        GroupRequest req;
        bool has_period = false, has_on = false, has_limit = false;
        req.period = field_number(
            item, {"period", "period_s", "period_seconds", "cycle",
                   "cycle_period", "periodSec", "T"}, has_period);
        req.on_time = field_number(
            item, {"on_time", "on_time_s", "ontime", "on", "pulse_width",
                   "pulse_duration", "pulse", "ton", "t_on", "on_duration",
                   "power_on_time", "energize_time"}, has_on);
        req.limit = field_number(
            item, {"limit", "limit_rise", "threshold", "temp_limit",
                   "rise_limit", "upper_limit", "cutoff", "max_rise_limit"},
            has_limit);
        bool has_x = false;
        double x = field_number(item, {"probe_x", "probe", "sensor_x", "x"},
                                has_x);
        if (has_x) req.probe_x = x;
        bool has_modes = false;
        double modes = field_number(item, {"mode_count", "modes"}, has_modes);
        if (has_modes) req.mode_count = static_cast<int>(modes);

        if (!has_period) {
            out.error = "group " + std::to_string(i) +
                         ": missing numeric \"period\" (seconds, 0.01..1)";
            return out;
        }
        if (!has_on) {
            out.error = "group " + std::to_string(i) +
                         ": missing numeric \"on_time\" (must be >0 and <period)";
            return out;
        }
        if (!has_limit) {
            out.error = "group " + std::to_string(i) +
                         ": missing numeric \"limit\" (temperature-rise upper bound)";
            return out;
        }
        std::string verr = validate_request(req);
        if (!verr.empty()) {
            out.error = "group " + std::to_string(i) + ": " + verr;
            return out;
        }
        out.groups.push_back(req);
    }
    out.ok = true;
    return out;
}

ParsedRequest parse_batch_body(const std::string& body) {
    Value root;
    std::string jerr;
    if (!minjson::parse(body, root, jerr)) {
        return {false, jerr, {}};
    }
    return extract_groups(root);
}

/* ----------------------- response building ---------------------------- */

Value segment_json(const Segment& s) {
    Value o(Value::Object);
    o.object.emplace_back("start_index", Value(s.start_index));
    o.object.emplace_back("end_index", Value(s.end_index));
    o.object.emplace_back("start_phase", Value(s.start_phase));
    o.object.emplace_back("end_phase", Value(s.end_phase));
    return o;
}

Value batch_response_json(const std::vector<GroupRequest>& reqs,
                           const BatchResult& br) {
    Value root(Value::Object);
    root.object.emplace_back("ok", Value(true));
    root.object.emplace_back("service", Value("thermal-batch"));
    root.object.emplace_back("version", Value(version()));
    root.object.emplace_back("phase_count", Value(kPhaseCount));
    root.object.emplace_back("probe_x", Value(kQuarterX));
    root.object.emplace_back("max_groups", Value(kMaxGroups));
    root.object.emplace_back("count", Value(static_cast<int>(reqs.size())));
    root.object.emplace_back("solve_cpu_seconds",
                              Value(br.solve_cpu_seconds));

    Value groups(Value::Array);
    for (size_t i = 0; i < reqs.size(); ++i) {
        const GroupRequest& req = reqs[i];
        const GroupResult& gr = br.groups[i];
        Value g(Value::Object);
        g.object.emplace_back("index", Value(static_cast<int>(i)));
        g.object.emplace_back("period", Value(req.period));
        g.object.emplace_back("on_time", Value(req.on_time));
        g.object.emplace_back("limit", Value(req.limit));
        g.object.emplace_back("probe_x", Value(req.probe_x));
        if (!gr.ok) {
            g.object.emplace_back("ok", Value(false));
            g.object.emplace_back("error", Value(gr.error));
            groups.array.push_back(std::move(g));
            continue;
        }
        g.object.emplace_back("ok", Value(true));
        g.object.emplace_back("max_rise", Value(gr.max_rise));
        g.object.emplace_back("max_temperature_rise", Value(gr.max_rise));
        g.object.emplace_back("peak_rise", Value(gr.max_rise));
        g.object.emplace_back("max_index", Value(gr.max_index));
        g.object.emplace_back("max_phase", Value(gr.max_phase));

        Value segs(Value::Array);
        Value pairs(Value::Array);
        for (const Segment& s : gr.forbidden) {
            segs.array.push_back(segment_json(s));
            Value pair(Value::Array);
            pair.array.emplace_back(Value(s.start_index));
            pair.array.emplace_back(Value(s.end_index));
            pairs.array.push_back(std::move(pair));
        }
        g.object.emplace_back("forbidden_segments", std::move(segs));
        g.object.emplace_back("segments", std::move(pairs));
        g.object.emplace_back("segment_count",
                              Value(static_cast<int>(gr.forbidden.size())));
        groups.array.push_back(std::move(g));
    }
    root.object.emplace_back("groups", std::move(groups));
    return root;
}

Value error_json(const std::string& message, const char* code) {
    Value root(Value::Object);
    root.object.emplace_back("ok", Value(false));
    root.object.emplace_back("error", Value(message));
    root.object.emplace_back("code", Value(code));
    return root;
}

std::string solve_body(const std::string& body, int& http_status) {
    ParsedRequest pr = parse_batch_body(body);
    if (!pr.ok) {
        http_status = 400;
        return minjson::dump(error_json(pr.error, "invalid_request"));
    }
    try {
        BatchResult br = solve_batch(pr.groups);
        http_status = 200;
        return minjson::dump(batch_response_json(pr.groups, br));
    } catch (const std::exception& e) {
        http_status = 500;
        return minjson::dump(error_json(std::string("solver failure: ") + e.what(),
                                        "internal_error"));
    }
}

/* ----------------------------- HTTP ----------------------------------- */

void send_all(int fd, const std::string& data) {
    size_t sent = 0;
    while (sent < data.size()) {
        ssize_t n = ::send(fd, data.data() + sent, data.size() - sent,
                           MSG_NOSIGNAL);
        if (n <= 0) return;
        sent += static_cast<size_t>(n);
    }
}

void send_http(int fd, int status, const std::string& content_type,
               const std::string& body) {
    const char* reason = "OK";
    if (status == 400) reason = "Bad Request";
    else if (status == 404) reason = "Not Found";
    else if (status == 405) reason = "Method Not Allowed";
    else if (status == 500) reason = "Internal Server Error";

    std::ostringstream h;
    h << "HTTP/1.1 " << status << " " << reason << "\r\n"
      << "Content-Type: " << content_type << "; charset=utf-8\r\n"
      << "Content-Length: " << body.size() << "\r\n"
      << "Connection: close\r\n"
      << "Access-Control-Allow-Origin: *\r\n"
      << "Access-Control-Allow-Methods: GET, POST, OPTIONS\r\n"
      << "Access-Control-Allow-Headers: Content-Type\r\n"
      << "\r\n";
    std::string head = h.str();
    send_all(fd, head);
    send_all(fd, body);
}

const char* kIndexHtml = R"HTML(<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8">
<title>热条周期脉冲批算服务</title>
<style>
body{font-family:system-ui,sans-serif;max-width:960px;margin:2rem auto;padding:0 1rem;color:#1a2233}
h1{font-size:1.4rem} textarea{width:100%;height:220px;font-family:ui-monospace,monospace;font-size:13px}
button{padding:.6rem 1.4rem;font-size:1rem;margin:.6rem 0;cursor:pointer}
pre{background:#0f172a;color:#d7e3f4;padding:1rem;border-radius:8px;overflow:auto;font-size:13px}
code{background:#eef2f7;padding:.1rem .35rem;border-radius:4px}
</style></head><body>
<h1>热条周期脉冲试验 · 批算 API（C++ 求解库）</h1>
<p>端点 <code>POST /api/v1/batch</code>，一次最多 32 组。每组字段：
<code>period</code>（0.01–1 秒）、<code>on_time</code>（&gt;0 且 &lt;period）、
<code>limit</code>（温升上限）。采样 2000 相位，探头位于距左端 1/4。</p>
<textarea id="req">{"groups":[
  {"period":0.1,"on_time":0.03,"limit":0.009}
]}</textarea><br>
<button onclick="run()">提交批算</button>
<pre id="out">结果将显示在这里…</pre>
<script>
async function run(){
  const body=document.getElementById('req').value;
  document.getElementById('out').textContent='计算中…';
  try{
    const r=await fetch('/api/v1/batch',{method:'POST',
      headers:{'Content-Type':'application/json'},body});
    const t=await r.text();
    let j; try{j=JSON.parse(t);}catch(e){document.getElementById('out').textContent=t;return;}
    document.getElementById('out').textContent=JSON.stringify(j,null,2);
  }catch(e){document.getElementById('out').textContent='请求失败: '+e;}
}
</script></body></html>)HTML";

void handle_client(int cfd) {
    struct timeval tv{15, 0};
    setsockopt(cfd, SOL_SOCKET, SO_RCVTIMEO, &tv, sizeof(tv));

    std::string buf;
    char tmp[8192];
    const size_t kMaxHeader = 64 * 1024;
    while (buf.find("\r\n\r\n") == std::string::npos) {
        ssize_t n = ::recv(cfd, tmp, sizeof(tmp), 0);
        if (n <= 0) return;
        buf.append(tmp, static_cast<size_t>(n));
        if (buf.size() > kMaxHeader) return;
    }
    size_t header_end = buf.find("\r\n\r\n");
    std::string header_block = buf.substr(0, header_end);
    std::string body = buf.substr(header_end + 4);

    std::istringstream hs(header_block);
    std::string request_line;
    if (!std::getline(hs, request_line)) return;
    if (!request_line.empty() && request_line.back() == '\r')
        request_line.pop_back();

    std::string method, target, http_version;
    {
        std::istringstream rl(request_line);
        rl >> method >> target >> http_version;
    }
    std::string path = target;
    if (size_t q = path.find('?'); q != std::string::npos) path.resize(q);
    while (path.size() > 1 && path.back() == '/') path.pop_back();

    long content_length = 0;
    std::string hline;
    while (std::getline(hs, hline)) {
        if (!hline.empty() && hline.back() == '\r') hline.pop_back();
        size_t colon = hline.find(':');
        if (colon == std::string::npos) continue;
        std::string name = hline.substr(0, colon);
        std::string value = hline.substr(colon + 1);
        while (!value.empty() && (value[0] == ' ' || value[0] == '\t'))
            value.erase(value.begin());
        for (char& c : name) c = static_cast<char>(::tolower(static_cast<unsigned char>(c)));
        if (name == "content-length") content_length = std::strtol(value.c_str(), nullptr, 10);
    }
    if (content_length < 0 || content_length > 4 * 1024 * 1024) {
        send_http(cfd, 400, "application/json",
                  minjson::dump(error_json("invalid Content-Length", "bad_request")));
        return;
    }
    while (static_cast<long>(body.size()) < content_length) {
        ssize_t n = ::recv(cfd, tmp, sizeof(tmp), 0);
        if (n <= 0) break;
        body.append(tmp, static_cast<size_t>(n));
    }
    if (static_cast<long>(body.size()) > content_length)
        body.resize(static_cast<size_t>(content_length));

    if (method == "OPTIONS") {
        send_http(cfd, 204, "application/json", "");
        return;
    }

    if (method == "GET" && (path == "/healthz" || path == "/health")) {
        Value v(Value::Object);
        v.object.emplace_back("ok", Value(true));
        v.object.emplace_back("status", Value("ok"));
        v.object.emplace_back("service", Value("thermal-batch"));
        v.object.emplace_back("version", Value(version()));
        send_http(cfd, 200, "application/json", minjson::dump(v));
        return;
    }

    if (method == "GET" && (path == "/" || path == "/index.html")) {
        send_http(cfd, 200, "text/html; charset=utf-8", kIndexHtml);
        return;
    }

    if (method == "GET" && (path == "/api" || path == "/api/v1" || path == "/help")) {
        Value v(Value::Object);
        v.object.emplace_back("ok", Value(true));
        v.object.emplace_back("service", Value("thermal-batch"));
        v.object.emplace_back("version", Value(version()));
        Value endpoints(Value::Array);
        endpoints.array.emplace_back(Value("POST /api/v1/batch"));
        endpoints.array.emplace_back(Value("POST /batch (alias)"));
        endpoints.array.emplace_back(Value("GET /healthz"));
        v.object.emplace_back("endpoints", std::move(endpoints));
        v.object.emplace_back("schema", Value(
            "{\"groups\":[{\"period\":0.1,\"on_time\":0.03,\"limit\":0.009}]}"));
        send_http(cfd, 200, "application/json", minjson::dump(v));
        return;
    }

    const bool batch_path =
        path == "/" || path == "/api/v1" || path == "/api/v1/batch" ||
        path == "/api/batch" || path == "/batch" || path == "/solve" ||
        path == "/api/v1/solve" || path == "/api/solve";
    if (method == "POST" && batch_path) {
        int status = 200;
        std::string resp = solve_body(body, status);
        send_http(cfd, status, "application/json", resp);
        return;
    }

    if (method != "GET" && method != "POST") {
        send_http(cfd, 405, "application/json",
                  minjson::dump(error_json("method not allowed: " + method,
                                           "method_not_allowed")));
        return;
    }
    send_http(cfd, 404, "application/json",
              minjson::dump(error_json("not found: " + method + " " + path,
                                       "not_found")));
}

int run_server(const std::string& host, int port) {
    int lfd = ::socket(AF_INET, SOCK_STREAM, 0);
    if (lfd < 0) {
        std::perror("socket");
        return 1;
    }
    int yes = 1;
    setsockopt(lfd, SOL_SOCKET, SO_REUSEADDR, &yes, sizeof(yes));

    struct sockaddr_in addr{};
    addr.sin_family = AF_INET;
    addr.sin_port = htons(static_cast<uint16_t>(port));
    if (::inet_pton(AF_INET, host.c_str(), &addr.sin_addr) != 1) {
        std::cerr << "invalid bind host: " << host << "\n";
        ::close(lfd);
        return 1;
    }
    if (::bind(lfd, reinterpret_cast<struct sockaddr*>(&addr), sizeof(addr)) < 0) {
        std::perror("bind");
        ::close(lfd);
        return 1;
    }
    if (::listen(lfd, 64) < 0) {
        std::perror("listen");
        ::close(lfd);
        return 1;
    }
    std::cout << "thermal-batch " << version() << " listening on http://"
              << host << ":" << port << " (POST /api/v1/batch)\n";
    std::cout.flush();

    while (true) {
        int cfd = ::accept(lfd, nullptr, nullptr);
        if (cfd < 0) {
            if (errno == EINTR) continue;
            std::perror("accept");
            continue;
        }
        std::thread([cfd] {
            handle_client(cfd);
            ::close(cfd);
        }).detach();
    }
}

/* ----------------------------- CLI ------------------------------------ */

std::string read_all_stdin() {
    std::istreambuf_iterator<char> begin(std::cin), end;
    return std::string(begin, end);
}

int cmd_solve(int argc, char** argv) {
    std::string body;
    if (argc >= 2) {
        std::ifstream f(argv[1], std::ios::binary);
        if (!f) {
            std::cerr << "cannot open request file: " << argv[1] << "\n";
            return 2;
        }
        std::ostringstream ss;
        ss << f.rdbuf();
        body = ss.str();
    } else {
        body = read_all_stdin();
    }
    int status = 200;
    std::string resp = solve_body(body, status);
    std::cout << resp << "\n";
    return status == 200 ? 0 : 1;
}

int cmd_serve(int argc, char** argv) {
    std::string host = "0.0.0.0";
    int port = 8080;
    if (const char* envp = std::getenv("TB_PORT")) port = std::atoi(envp);
    if (const char* envp = std::getenv("PORT")) port = std::atoi(envp);
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--host" && i + 1 < argc) host = argv[++i];
        else if (a == "--port" && i + 1 < argc) port = std::atoi(argv[++i]);
        else if (a.rfind("--host=", 0) == 0) host = a.substr(7);
        else if (a.rfind("--port=", 0) == 0) port = std::atoi(a.substr(7).c_str());
        else {
            std::cerr << "unknown serve argument: " << a << "\n";
            return 2;
        }
    }
    if (port <= 0 || port > 65535) {
        std::cerr << "invalid port\n";
        return 2;
    }
    return run_server(host, port);
}

int cmd_check(const std::string& url) {
    std::string u = url;
    const std::string prefix = "http://";
    if (u.rfind(prefix, 0) == 0) u = u.substr(prefix.size());
    std::string hostport = u;
    std::string path = "/";
    if (size_t slash = u.find('/'); slash != std::string::npos) {
        hostport = u.substr(0, slash);
        path = u.substr(slash);
    }
    std::string host = hostport;
    int port = 80;
    if (size_t colon = hostport.find(':'); colon != std::string::npos) {
        host = hostport.substr(0, colon);
        port = std::atoi(hostport.substr(colon + 1).c_str());
    }
    int fd = ::socket(AF_INET, SOCK_STREAM, 0);
    if (fd < 0) return 1;
    struct sockaddr_in addr{};
    addr.sin_family = AF_INET;
    addr.sin_port = htons(static_cast<uint16_t>(port));
    if (::inet_pton(AF_INET, host.c_str(), &addr.sin_addr) != 1) {
        ::close(fd);
        return 1;
    }
    if (::connect(fd, reinterpret_cast<struct sockaddr*>(&addr), sizeof(addr)) < 0) {
        ::close(fd);
        return 1;
    }
    std::string req = "GET " + path + " HTTP/1.0\r\nHost: " + hostport +
                      "\r\nConnection: close\r\n\r\n";
    send_all(fd, req);
    std::string resp;
    char buf[4096];
    ssize_t n;
    while ((n = ::recv(fd, buf, sizeof(buf), 0)) > 0)
        resp.append(buf, static_cast<size_t>(n));
    ::close(fd);
    bool http_ok = resp.find("200") != std::string::npos &&
                   (resp.find("\"ok\":true") != std::string::npos ||
                    resp.find("\"status\":\"ok\"") != std::string::npos);
    if (http_ok) {
        std::cout << "health check OK: " << url << "\n";
        return 0;
    }
    std::cerr << "health check failed for " << url << "\n"
              << resp.substr(0, std::min<size_t>(resp.size(), 400)) << "\n";
    return 1;
}

GroupRequest deterministic_group(int i) {
    // Deterministic in-range spread covering short/long periods and
    // small/large on-fractions and limits.
    static const double periods[] = {0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0};
    GroupRequest r;
    r.period = periods[i % 7];
    double frac = 0.05 + 0.9 * ((i * 37 % 100) / 100.0);  // 0.05..0.95
    r.on_time = r.period * frac * 0.999;  // strictly shorter than period
    r.limit = 0.0005 + 0.02 * ((i * 53 % 100) / 100.0);
    return r;
}

int cmd_bench(int argc, char** argv) {
    int n = (argc >= 2) ? std::atoi(argv[1]) : kMaxGroups;
    n = std::max(1, std::min(n, kMaxGroups));
    std::vector<GroupRequest> reqs;
    for (int i = 0; i < n; ++i) reqs.push_back(deterministic_group(i));

    auto t0 = std::chrono::steady_clock::now();
    BatchResult br = solve_batch(reqs);
    auto t1 = std::chrono::steady_clock::now();
    double wall = std::chrono::duration<double>(t1 - t0).count();

    int ok = 0, seg_total = 0;
    double peak = 0.0;
    for (const auto& g : br.groups) {
        if (g.ok) ++ok;
        seg_total += static_cast<int>(g.forbidden.size());
        peak = std::max(peak, g.max_rise);
    }
    Value v(Value::Object);
    v.object.emplace_back("groups", Value(n));
    v.object.emplace_back("solved_ok", Value(ok));
    v.object.emplace_back("solve_cpu_seconds", Value(br.solve_cpu_seconds));
    v.object.emplace_back("wall_seconds", Value(wall));
    v.object.emplace_back("segments_total", Value(seg_total));
    v.object.emplace_back("max_rise_over_batch", Value(peak));
    std::cout << minjson::dump(v) << "\n";
    std::cerr << "bench: " << n << " groups, CPU " << br.solve_cpu_seconds
              << " s, wall " << wall << " s (budget 1.0 s single core)\n";
    return (ok == n && br.solve_cpu_seconds <= 1.0) ? 0 : 1;
}

int cmd_selftest() {
    int failures = 0;
    auto check = [&](bool cond, const std::string& what) {
        std::cout << (cond ? "PASS" : "FAIL") << "  " << what << "\n";
        if (!cond) ++failures;
    };

    // 1. The worked example from the task statement.
    GroupRequest ex;
    ex.period = 0.1;
    ex.on_time = 0.03;
    ex.limit = 0.009;
    GroupResult r = solve_group(ex);
    check(r.ok, "example group solves");
    const double expected_peak = 0.009328649486259121;
    check(std::fabs(r.max_rise - expected_peak) < 1e-9,
          "example max rise = " + std::to_string(r.max_rise) +
              " (expected ~0.00932865, task tolerance 1e-5)");
    check(std::fabs(r.max_rise - 0.00932865) <= 0.00001,
          "example max within task tolerance 1e-5");
    check(r.max_index == 809, "example peak at sample index 809 (got " +
                                  std::to_string(r.max_index) + ")");
    check(r.forbidden.size() == 1,
          "example has exactly one forbidden segment (got " +
              std::to_string(r.forbidden.size()) + ")");
    if (!r.forbidden.empty()) {
        const Segment& s = r.forbidden[0];
        check(s.start_index == 671 && s.end_index == 1006,
              "example segment exactly [671, 1006] (got [" +
                  std::to_string(s.start_index) + "," +
                  std::to_string(s.end_index) + "])");
        check(std::abs(s.start_index - 671) <= 2 &&
                  std::abs(s.end_index - 1006) <= 2,
              "example endpoints within +/-2 phases");
    }

    // 2. C ABI smoke test on the same example.
    tb_input in{0.1, 0.03, 0.009, -1.0, 0, 0};
    tb_batch* b = nullptr;
    int crc = tb_batch_create(&in, 1, &b);
    check(crc == TB_OK && b != nullptr, "C ABI tb_batch_create");
    if (b) {
        check(tb_batch_group_status(b, 0) == TB_OK, "C ABI group status ok");
        check(std::fabs(tb_batch_max_rise(b, 0) - expected_peak) < 1e-9,
              "C ABI max rise matches C++ API");
        check(tb_batch_segment_count(b, 0) == 1, "C ABI segment count");
        int s = -1, e = -1;
        tb_batch_segment(b, 0, 0, &s, &e);
        check(s == 671 && e == 1006, "C ABI segment [671,1006]");
        tb_batch_destroy(b);
    }

    // 3. Validation rejects the contract violations.
    GroupRequest bad1 = ex; bad1.on_time = 0.1;
    check(!validate_request(bad1).empty(), "on_time == period rejected");
    GroupRequest bad2 = ex; bad2.on_time = 0.0;
    check(!validate_request(bad2).empty(), "on_time == 0 rejected");
    GroupRequest bad3 = ex; bad3.period = 0.001;
    check(!validate_request(bad3).empty(), "period below 0.01 rejected");
    GroupRequest bad4 = ex; bad4.limit = -1.0;
    check(!validate_request(bad4).empty(), "negative limit rejected");

    // 4. A 32-group full batch must fit the 1 s single-core CPU budget.
    std::vector<GroupRequest> reqs;
    for (int i = 0; i < kMaxGroups; ++i) reqs.push_back(deterministic_group(i));
    BatchResult br = solve_batch(reqs);
    bool all_ok = true;
    for (const auto& g : br.groups) all_ok = all_ok && g.ok;
    check(all_ok, "all 32 deterministic groups solve");
    check(br.solve_cpu_seconds <= 1.0,
          "32-group batch CPU time " + std::to_string(br.solve_cpu_seconds) +
              " s <= 1.0 s");

    // 5. Wrap-split path: craft a request whose forbidden set touches both
    //    ends of the grid (low threshold on a hot near-continuous cycle).
    GroupRequest wrap;
    wrap.period = 0.01;
    wrap.on_time = 0.0099;
    wrap.limit = 0.024;
    GroupResult wr = solve_group(wrap);
    check(wr.ok, "wrap case solves");
    if (wr.ok) {
        // With limit 0.024 the hot plateau covers most of the cycle; the
        // segment list must be well-formed and indices ordered/in-range.
        bool well_formed = true;
        for (const Segment& s : wr.forbidden) {
            if (s.start_index < 0 || s.end_index >= kPhaseCount ||
                s.start_index > s.end_index)
                well_formed = false;
        }
        check(well_formed, "wrap-case segments well formed (count=" +
                               std::to_string(wr.forbidden.size()) + ")");
    }

    if (failures == 0) {
        std::cout << "SELFTEST PASS (version " << version() << ")\n";
        return 0;
    }
    std::cout << "SELFTEST FAIL: " << failures << " check(s) failed\n";
    return 1;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc >= 2) {
        std::string cmd = argv[1];
        if (cmd == "serve") return cmd_serve(argc - 1, argv + 1);
        if (cmd == "solve") return cmd_solve(argc - 1, argv + 1);
        if (cmd == "selftest") return cmd_selftest();
        if (cmd == "bench") return cmd_bench(argc - 1, argv + 1);
        if (cmd == "check" && argc >= 3) return cmd_check(argv[2]);
        if (cmd == "--version" || cmd == "-v" || cmd == "version") {
            std::cout << "thermal-batch " << thermalbatch::version() << "\n";
            return 0;
        }
        if (cmd == "--help" || cmd == "-h" || cmd == "help") {
            std::cout
                << "thermal-batch " << thermalbatch::version() << "\n"
                   "Usage:\n"
                   "  thermal-batch serve [--host 0.0.0.0] [--port 8080]\n"
                   "  thermal-batch solve [request.json]   (stdin if omitted)\n"
                   "  thermal-batch selftest\n"
                   "  thermal-batch bench [group_count]\n"
                   "  thermal-batch check <url>\n";
            return 0;
        }
        std::cerr << "unknown command: " << cmd << "\n"
                     "try 'thermal-batch --help'\n";
        return 2;
    }
    // No arguments: run the service with defaults (container entrypoint).
    return run_server("0.0.0.0", 8080);
}
