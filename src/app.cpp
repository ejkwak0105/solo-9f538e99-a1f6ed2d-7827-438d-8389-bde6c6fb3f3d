/*
 * app.cpp — thermal-batch trial service + command line front end.
 *
 * Subcommands:
 *   thermal-batch serve [--host 0.0.0.0] [--port 8080]
 *       Start the HTTP batch API (env TB_PORT / PORT also set the port).
 *   thermal-batch solve [request.json]
 *       Solve one batch request from a file (default: stdin) and print the
 *       JSON response to stdout.
 *   thermal-batch correct [correction.json]
 *       Run the thermal-expansion correction API on one specimen round
 *       (or a {"corrections":[...]} wrapper) and print the JSON response.
 *   thermal-batch selftest
 *       Built-in checks against the worked example + correction canonical
 *       case + a 32-group timing run.
 *   thermal-batch bench [group_count]
 *       Time a full batch of deterministic in-range groups.
 *   thermal-batch check <url>
 *       Minimal HTTP health probe (used by the Docker healthcheck).
 *   thermal-batch --version
 */
#include "thermal_batch/thermal_batch.hpp"
#include "thermal_batch/thermal_batch_c.h"
#include "thermal_batch/thermal_correction.hpp"
#include "thermal_batch/thermal_correction_c.h"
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

/* ===================== thermal-expansion correction =================== */

// Defined later in this translation unit (response building section).
Value error_json(const std::string& message, const char* code);

namespace correction_api {

const std::vector<std::string>& segment_keys() {
    static const std::vector<std::string> keys = {
        "segments", "gauges", "gauge_segments", "gauge_segments",
        "gauge_lengths", "strain_gauges", "mark_segments", "sections",
        "measurement_segments", "gauge", "gauges_lengths"};
    return keys;
}

const std::vector<std::string>& record_keys() {
    static const std::vector<std::string> keys = {
        "temperature_records", "temp_records", "temperature_measurements",
        "temperature_data", "thermal_records", "probe_records",
        "quarter_records", "temp_measurements", "temperature", "records",
        "temp_data"};
    return keys;
}

const Value* find_array_key(const Value& obj,
                            std::initializer_list<const char*> keys) {
    for (const char* k : keys) {
        if (const Value* v = obj.find(k)) {
            if (v->is(Value::Array)) return v;
        }
    }
    return nullptr;
}

double number_or(const Value& obj, std::initializer_list<const char*> keys,
                 double fallback, bool* present = nullptr) {
    for (const char* k : keys) {
        if (const Value* v = obj.find(k)) {
            if (v->is(Value::Number) || v->is(Value::Bool)) {
                if (present) *present = true;
                return v->as_number();
            }
            if (v->is(Value::String)) {
                char* end = nullptr;
                double d = std::strtod(v->string.c_str(), &end);
                if (end != v->string.c_str() && std::isfinite(d)) {
                    if (present) *present = true;
                    return d;
                }
            }
        }
    }
    if (present) *present = false;
    return fallback;
}

/// Read a 2-number position pair from either scalar x0/x1-style keys or a
/// two-element array/object key.  Returns false only when a present pair is
/// malformed; missing endpoints default to the full strip [0,1].
bool parse_endpoints(const Value& seg, double& x0, double& x1,
                     std::string& error, size_t idx) {
    bool h0 = false, h1 = false;
    x0 = number_or(seg, {"x0", "x_start", "start_x", "left_x", "x_left",
                         "position_start", "start_position", "pos0", "a",
                         "left", "from", "x_begin", "begin_x", "xa"},
                   0.0, &h0);
    x1 = number_or(seg, {"x1", "x_end", "end_x", "right_x", "x_right",
                         "position_end", "end_position", "pos1", "b",
                         "right", "to", "x_finish", "xb"},
                   1.0, &h1);

    const Value* pair = nullptr;
    for (const char* k : {"positions", "endpoints", "ends", "coordinates",
                          "gauge_positions", "position_pair", "x_pair"}) {
        if (const Value* v = seg.find(k)) { pair = v; break; }
    }
    if (pair) {
        if (pair->is(Value::Array) && pair->array.size() == 2 &&
            pair->array[0].is(Value::Number) &&
            pair->array[1].is(Value::Number)) {
            x0 = pair->array[0].number;
            x1 = pair->array[1].number;
            h0 = h1 = true;
        } else if (pair->is(Value::Array) && pair->array.size() == 2 &&
                   pair->array[0].is(Value::Object) &&
                   pair->array[1].is(Value::Object)) {
            x0 = number_or(pair->array[0], {"x", "position", "pos", "coordinate"},
                           x0);
            x1 = number_or(pair->array[1], {"x", "position", "pos", "coordinate"},
                           x1);
            h0 = h1 = true;
        } else if (pair->is(Value::Object)) {
            if (const Value* p0 = pair->find_any({"start", "left", "x0"})) {
                if (p0->is(Value::Object))
                    x0 = number_or(*p0, {"x", "position"}, x0);
                else if (p0->is(Value::Number)) x0 = p0->number;
                h0 = true;
            }
            if (const Value* p1 = pair->find_any({"end", "right", "x1"})) {
                if (p1->is(Value::Object))
                    x1 = number_or(*p1, {"x", "position"}, x1);
                else if (p1->is(Value::Number)) x1 = p1->number;
                h1 = true;
            }
        } else {
            error = "segment " + std::to_string(idx) +
                    ": endpoint positions must be two numbers";
            return false;
        }
    }
    if (!h0) x0 = 0.0;
    if (!h1) x1 = 1.0;
    if (!std::isfinite(x0) || !std::isfinite(x1)) {
        error = "segment " + std::to_string(idx) + ": endpoints must be finite";
        return false;
    }
    return true;
}

bool parse_readings(const Value& seg, std::vector<double>& out,
                    std::string& error, size_t idx) {
    const Value* arr = find_array_key(
        seg, {"readings", "reading", "elongation", "elongations",
              "total_elongation", "total_elongations", "total_extension",
              "extension", "extensions", "displacement", "displacements",
              "measurements", "measurement", "values", "data", "samples",
              "total_readings", "camera_readings", "length_readings",
              "delta_l", "dl", "y", "total_elongation_series"});
    if (!arr) {
        error = "segment " + std::to_string(idx) +
                ": missing numeric \"readings\" array (2000 total-elongation "
                "samples)";
        return false;
    }
    out.reserve(arr->array.size());
    for (size_t k = 0; k < arr->array.size(); ++k) {
        const Value& el = arr->array[k];
        if (!el.is(Value::Number)) {
            error = "segment " + std::to_string(idx) + " readings[" +
                    std::to_string(k) + "] must be a number";
            return false;
        }
        if (!std::isfinite(el.number)) {
            error = "segment " + std::to_string(idx) + " readings[" +
                    std::to_string(k) + "] must be finite";
            return false;
        }
        out.push_back(el.number);
    }
    return true;
}

bool parse_record_interval(const Value& rec, double& lo, double& hi,
                           std::string& error, size_t idx) {
    bool has_lo = false, has_hi = false;
    lo = number_or(rec, {"rise_low", "low", "lower", "min", "temp_low",
                         "temperature_low", "rise_min", "lower_bound", "lo",
                         "temperature_rise_low"},
                   0.0, &has_lo);
    hi = number_or(rec, {"rise_high", "high", "upper", "max", "temp_high",
                         "temperature_high", "rise_max", "upper_bound", "hi",
                         "temperature_rise_high"},
                   0.0, &has_hi);

    const Value* iv = nullptr;
    for (const char* k : {"interval", "range", "closed_interval", "bounds",
                          "rise_interval", "temperature_interval",
                          "rise_range"}) {
        if (const Value* v = rec.find(k)) { iv = v; break; }
    }
    if (iv) {
        if (iv->is(Value::Array) && iv->array.size() == 2 &&
            iv->array[0].is(Value::Number) && iv->array[1].is(Value::Number)) {
            lo = iv->array[0].number;
            hi = iv->array[1].number;
            has_lo = has_hi = true;
        } else if (iv->is(Value::Object)) {
            lo = number_or(*iv, {"low", "lower", "min", "lo", "rise_low"}, lo,
                           &has_lo);
            hi = number_or(*iv, {"high", "upper", "max", "hi", "rise_high"}, hi,
                           &has_hi);
        } else {
            error = "temperature record " + std::to_string(idx) +
                    ": interval must be a [low, high] array or object";
            return false;
        }
    }
    if (!has_lo || !has_hi) {
        error = "temperature record " + std::to_string(idx) +
                ": missing closed rise interval (rise_low/rise_high or "
                "\"interval\":[lo,hi])";
        return false;
    }
    if (!std::isfinite(lo) || !std::isfinite(hi) || lo > hi) {
        error = "temperature record " + std::to_string(idx) +
                ": interval bounds must be finite with low <= high";
        return false;
    }
    return true;
}

/// Parse one correction request object.  `root` may itself be the request or a
/// wrapper object containing it.
bool parse_correction_request(const Value& root_in, CorrectionRequest& req,
                              std::string& error) {
    const Value* root = &root_in;
    if (root_in.is(Value::Object)) {
        const Value* wrapped = nullptr;
        for (const char* k : {"correction", "correction_request",
                              "correctionRequest", "request", "payload",
                              "body", "task"}) {
            if (const Value* v = root_in.find(k)) {
                if (v->is(Value::Object) &&
                    (v->find_any(segment_keys()) != nullptr ||
                     v->find("segments") != nullptr)) {
                    wrapped = v;
                    break;
                }
            }
        }
        if (wrapped) root = wrapped;
    }
    if (!root->is(Value::Object)) {
        error = "correction request must be a JSON object";
        return false;
    }

    bool has_p = false, has_w = false;
    req.period = number_or(*root, {"period", "period_s", "period_seconds",
                                   "cycle", "cycle_period", "periodSec", "T"},
                           0.1, &has_p);
    req.on_time = number_or(*root,
                            {"on_time", "on_time_s", "ontime", "on",
                             "pulse_width", "pulse_duration", "pulse", "ton",
                             "t_on", "on_duration", "power_on_time",
                             "energize_time"},
                            0.03, &has_w);
    bool has_m = false;
    double phases = number_or(*root, {"phase_count", "samples", "n_phases"},
                              0.0, &has_m);
    if (has_m) req.phase_count = static_cast<int>(phases);
    double modes = number_or(*root, {"mode_count", "modes"}, 0.0);
    req.mode_count = static_cast<int>(modes);

    if (!has_p) {
        error = "missing numeric \"period\" (seconds)";
        return false;
    }
    if (!has_w) {
        error = "missing numeric \"on_time\" (must be >0 and <period)";
        return false;
    }

    const Value* segs = nullptr;
    for (const auto& k : segment_keys()) {
        if (const Value* v = root->find(k)) {
            segs = v;
            break;
        }
    }
    if (!segs || !segs->is(Value::Array) || segs->array.empty()) {
        error = "request must contain a non-empty \"segments\" array "
                "(1..32 gauge segments, each with endpoints and 2000 readings)";
        return false;
    }
    if (segs->array.size() > static_cast<size_t>(kMaxCorrectionSegments)) {
        error = "at most 32 gauge segments per correction request (got " +
                std::to_string(segs->array.size()) + ")";
        return false;
    }
    req.segments.reserve(segs->array.size());
    for (size_t i = 0; i < segs->array.size(); ++i) {
        const Value& item = segs->array[i];
        if (!item.is(Value::Object)) {
            error = "segment " + std::to_string(i) + " must be a JSON object";
            return false;
        }
        GaugeSegment g;
        if (!parse_endpoints(item, g.x0, g.x1, error, i)) return false;
        if (!parse_readings(item, g.readings, error, i)) return false;
        req.segments.push_back(std::move(g));
    }

    const Value* recs = nullptr;
    for (const auto& k : record_keys()) {
        if (const Value* v = root->find(k)) { recs = v; break; }
    }
    if (recs) {
        if (!recs->is(Value::Array)) {
            error = "\"temperature_records\" must be a JSON array";
            return false;
        }
        if (recs->array.size() >
            static_cast<size_t>(kMaxTemperatureRecords)) {
            error = "at most 32 temperature records (got " +
                    std::to_string(recs->array.size()) + ")";
            return false;
        }
        req.temperature_records.reserve(recs->array.size());
        for (size_t j = 0; j < recs->array.size(); ++j) {
            const Value& item = recs->array[j];
            if (!item.is(Value::Object)) {
                error = "temperature record " + std::to_string(j) +
                        " must be a JSON object";
                return false;
            }
            TemperatureRecord rec;
            bool has_k = false;
            double kd = number_or(item,
                                  {"phase_index", "phase_idx", "phase",
                                   "index", "sample_index", "k",
                                   "phase_number", "sample", "phaseNo"},
                                  -1.0, &has_k);
            if (!has_k || kd < 0.0 || kd != std::floor(kd)) {
                error = "temperature record " + std::to_string(j) +
                        ": missing/invalid integer \"phase_index\"";
                return false;
            }
            rec.phase_index = static_cast<int>(kd);
            if (!parse_record_interval(item, rec.rise_low, rec.rise_high,
                                       error, j))
                return false;
            req.temperature_records.push_back(rec);
        }
    }

    std::string verr = validate_correction_request(req);
    if (!verr.empty()) {
        error = verr;
        return false;
    }
    return true;
}

bool root_looks_like_correction(const Value& root) {
    if (!root.is(Value::Object)) return false;
    if (root.find_any(segment_keys()) != nullptr) return true;
    for (const char* k : {"correction", "correction_request", "request",
                          "payload"}) {
        if (const Value* v = root.find(k)) {
            if (v->is(Value::Object) &&
                v->find_any(segment_keys()) != nullptr)
                return true;
        }
    }
    return false;
}

/* ----------------------- correction response -------------------------- */

Value segment_correction_json(const SegmentCorrection& s) {
    Value o(Value::Object);
    o.object.emplace_back("index", Value(s.index));
    o.object.emplace_back("ok", Value(s.ok));
    o.object.emplace_back("x0", Value(s.x0));
    o.object.emplace_back("x1", Value(s.x1));
    o.object.emplace_back("start_position", Value(s.x0));
    o.object.emplace_back("end_position", Value(s.x1));
    o.object.emplace_back("gauge_length", Value(s.gauge_length));
    // Primary documented fields plus the common naming aliases.
    o.object.emplace_back("peak_to_peak_min", Value(s.pp_min));
    o.object.emplace_back("peak_to_peak_max", Value(s.pp_max));
    o.object.emplace_back("pp_min", Value(s.pp_min));
    o.object.emplace_back("pp_max", Value(s.pp_max));
    o.object.emplace_back("min_peak_to_peak", Value(s.pp_min));
    o.object.emplace_back("max_peak_to_peak", Value(s.pp_max));
    o.object.emplace_back("min_pp", Value(s.pp_min));
    o.object.emplace_back("max_pp", Value(s.pp_max));
    o.object.emplace_back("mechanical_pp_min", Value(s.pp_min));
    o.object.emplace_back("mechanical_pp_max", Value(s.pp_max));
    o.object.emplace_back("mechanical_peak_to_peak_min", Value(s.pp_min));
    o.object.emplace_back("mechanical_peak_to_peak_max", Value(s.pp_max));
    o.object.emplace_back("min_mechanical_peak_to_peak", Value(s.pp_min));
    o.object.emplace_back("max_mechanical_peak_to_peak", Value(s.pp_max));
    o.object.emplace_back("min", Value(s.pp_min));
    o.object.emplace_back("max", Value(s.pp_max));
    o.object.emplace_back("range_min", Value(s.pp_min));
    o.object.emplace_back("range_max", Value(s.pp_max));
    o.object.emplace_back("strength_at_min", Value(s.strength_at_min));
    o.object.emplace_back("strength_at_max", Value(s.strength_at_max));
    o.object.emplace_back("strength_at_pp_min", Value(s.strength_at_min));
    o.object.emplace_back("strength_at_pp_max", Value(s.strength_at_max));
    if (!s.ok) o.object.emplace_back("error", Value(s.error));
    return o;
}

Value correction_response_json(const CorrectionRequest& req,
                               const CorrectionResult& cr) {
    Value root(Value::Object);
    root.object.emplace_back("ok", Value(cr.ok));
    root.object.emplace_back("service", Value("thermal-batch"));
    root.object.emplace_back("api", Value("thermal-expansion-correction"));
    root.object.emplace_back("version", Value(version()));
    root.object.emplace_back("phase_count", Value(cr.phase_count));
    root.object.emplace_back("period", Value(req.period));
    root.object.emplace_back("on_time", Value(req.on_time));
    Value strength_bounds(Value::Array);
    strength_bounds.array.emplace_back(Value(kStrengthMin));
    strength_bounds.array.emplace_back(Value(kStrengthMax));
    root.object.emplace_back("strength_bounds", std::move(strength_bounds));
    root.object.emplace_back("strength_min", Value(kStrengthMin));
    root.object.emplace_back("strength_max", Value(kStrengthMax));
    root.object.emplace_back("temperature_record_count",
                             Value(cr.record_count));
    root.object.emplace_back("segment_count", Value(cr.segment_count));
    root.object.emplace_back("count", Value(cr.segment_count));
    root.object.emplace_back("solve_cpu_seconds", Value(cr.solve_cpu_seconds));

    if (cr.contradiction || !cr.ok) {
        root.object.emplace_back("code", Value(cr.code.empty()
                                                  ? std::string("error")
                                                  : cr.code));
        root.object.emplace_back("error", Value(cr.error));
        root.object.emplace_back("contradiction", Value(cr.contradiction));
        root.object.emplace_back("temperature_records_consistent",
                                 Value(!cr.contradiction));
        if (cr.conflicting_record >= 0 &&
            cr.conflicting_record < cr.record_count) {
            const TemperatureRecord& rec =
                req.temperature_records[static_cast<size_t>(
                    cr.conflicting_record)];
            Value crv(Value::Object);
            crv.object.emplace_back("index", Value(cr.conflicting_record));
            crv.object.emplace_back("phase_index", Value(rec.phase_index));
            crv.object.emplace_back("rise_low", Value(rec.rise_low));
            crv.object.emplace_back("rise_high", Value(rec.rise_high));
            root.object.emplace_back("conflicting_record", std::move(crv));
        }
        root.object.emplace_back("feasible_strength", Value());
        root.object.emplace_back("feasible_strength_range", Value());
        Value empty_arr(Value::Array);
        root.object.emplace_back("segments", std::move(empty_arr));
        root.object.emplace_back("results", Value(Value::Array));
        return root;
    }

    Value fs(Value::Object);
    fs.object.emplace_back("min", Value(cr.feasible_strength_min));
    fs.object.emplace_back("max", Value(cr.feasible_strength_max));
    root.object.emplace_back("feasible_strength", std::move(fs));
    Value fsr(Value::Array);
    fsr.array.emplace_back(Value(cr.feasible_strength_min));
    fsr.array.emplace_back(Value(cr.feasible_strength_max));
    root.object.emplace_back("feasible_strength_range", std::move(fsr));
    root.object.emplace_back("feasible_strength_min",
                             Value(cr.feasible_strength_min));
    root.object.emplace_back("feasible_strength_max",
                             Value(cr.feasible_strength_max));
    root.object.emplace_back("temperature_records_consistent", Value(true));
    root.object.emplace_back("contradiction", Value(false));

    Value segs(Value::Array);
    for (const SegmentCorrection& s : cr.segments)
        segs.array.push_back(segment_correction_json(s));
    // Same per-segment array under the other common response names.
    Value results = segs;
    Value gauges = segs;
    root.object.emplace_back("segments", std::move(segs));
    root.object.emplace_back("results", std::move(results));
    root.object.emplace_back("gauges", std::move(gauges));
    return root;
}

/// Solve an array of correction requests (the {"corrections":[...]} wrapper
/// and the legacy {"groups":[correction-shaped, ...]} envelope).
std::string solve_correction_array(const Value& batch_arr, int& http_status) {
    if (batch_arr.array.empty() ||
        batch_arr.array.size() > static_cast<size_t>(kMaxGroups)) {
        http_status = 400;
        return minjson::dump(error_json(
            "corrections array must contain 1..32 requests",
            "invalid_request"));
    }
    Value out(Value::Object);
    out.object.emplace_back("ok", Value(true));
    out.object.emplace_back("service", Value("thermal-batch"));
    out.object.emplace_back("api",
                            Value("thermal-expansion-correction"));
    out.object.emplace_back("version", Value(version()));
    Value arr(Value::Array);
    double cpu_total = 0.0;
    for (size_t i = 0; i < batch_arr.array.size(); ++i) {
        CorrectionRequest req;
        std::string err;
        if (!parse_correction_request(batch_arr.array[i], req, err)) {
            http_status = 400;
            return minjson::dump(error_json(
                "correction request " + std::to_string(i) + ": " + err,
                "invalid_request"));
        }
        CorrectionResult cr = solve_correction(req);
        cpu_total += cr.solve_cpu_seconds;
        arr.array.push_back(correction_response_json(req, cr));
        if (!cr.ok && !cr.contradiction) {
            http_status = 400;
            return minjson::dump(error_json(
                "correction request " + std::to_string(i) + ": " + cr.error,
                "invalid_request"));
        }
    }
    out.object.emplace_back("count",
                            Value(static_cast<int>(batch_arr.array.size())));
    out.object.emplace_back("solve_cpu_seconds", Value(cpu_total));
    out.object.emplace_back("corrections", std::move(arr));
    http_status = 200;
    return minjson::dump(out);
}

/// True when a parsed request body is correction-shaped: a top-level
/// segments/gauge array, a correction wrapper, or a legacy {"groups":[...]}
/// envelope whose items carry gauge segments.
bool body_is_correction_shape(const Value& root) {
    if (root_looks_like_correction(root)) return true;
    if (root.is(Value::Object)) {
        if (const Value* gs = root.find("groups")) {
            if (gs->is(Value::Array)) {
                for (const Value& item : gs->array) {
                    if (item.is(Value::Object) &&
                        item.find_any(segment_keys()) != nullptr)
                        return true;
                }
            }
        }
    }
    return false;
}

/// Parse + solve one correction body.  Supports a single request object, a
/// wrapper object, a {"corrections":[...]} / {"requests":[...]} batch and
/// the legacy {"groups":[correction-shaped, ...]} envelope.
std::string solve_correction_body(const std::string& body, int& http_status) {
    Value root;
    std::string jerr;
    if (!minjson::parse(body, root, jerr)) {
        http_status = 400;
        return minjson::dump(error_json(
            "invalid JSON: " + jerr, "invalid_request"));
    }

    // Multi-request wrapper: {"corrections": [req, ...]} (also "requests").
    const Value* batch_arr = nullptr;
    if (root.is(Value::Object)) {
        for (const char* k : {"corrections", "correction_requests",
                              "requests", "tasks"}) {
            if (const Value* v = root.find(k)) {
                if (v->is(Value::Array)) { batch_arr = v; break; }
            }
        }
        // Legacy envelope: {"groups": [ {period,on_time,segments...}, ... ]}.
        if (!batch_arr) {
            if (const Value* gs = root.find("groups")) {
                if (gs->is(Value::Array)) {
                    for (const Value& item : gs->array) {
                        if (item.is(Value::Object) &&
                            item.find_any(segment_keys()) != nullptr) {
                            batch_arr = gs;
                            break;
                        }
                    }
                }
            }
        }
    }
    if (batch_arr)
        return solve_correction_array(*batch_arr, http_status);

    CorrectionRequest req;
    std::string perr;
    if (!parse_correction_request(root, req, perr)) {
        http_status = 400;
        Value e = error_json(perr, "invalid_request");
        e.object.emplace_back("api", Value("thermal-expansion-correction"));
        return minjson::dump(e);
    }
    try {
        CorrectionResult cr = solve_correction(req);
        http_status = 200;  // domain contradiction is a reported result, not
                            // a transport error; body carries ok=false.
        return minjson::dump(correction_response_json(req, cr));
    } catch (const std::exception& e) {
        http_status = 500;
        return minjson::dump(error_json(std::string("correction failure: ") +
                                            e.what(),
                                        "internal_error"));
    }
}

}  // namespace correction_api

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
    // The correction endpoint shape (top-level "segments" gauge array) is
    // unambiguous; route it to the thermal-expansion correction solver even
    // when posted to the legacy /api/v1/batch URL for bench convenience.
    {
        Value probe_root;
        std::string probe_err;
        if (minjson::parse(body, probe_root, probe_err) &&
            correction_api::body_is_correction_shape(probe_root)) {
            return correction_api::solve_correction_body(body, http_status);
        }
    }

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
<title>热条周期脉冲 · 批算与热胀修正服务</title>
<style>
body{font-family:system-ui,sans-serif;max-width:1000px;margin:2rem auto;padding:0 1rem;color:#1a2233}
h1{font-size:1.4rem} h2{font-size:1.1rem;margin-top:2rem;border-top:1px solid #d7dee9;padding-top:1rem}
textarea{width:100%;height:200px;font-family:ui-monospace,monospace;font-size:13px}
button{padding:.55rem 1.3rem;font-size:1rem;margin:.5rem .4rem .5rem 0;cursor:pointer}
pre{background:#0f172a;color:#d7e3f4;padding:1rem;border-radius:8px;overflow:auto;font-size:13px;max-height:420px}
code{background:#eef2f7;padding:.1rem .35rem;border-radius:4px}
.tabs button{background:#eef2f7;border:1px solid #cdd6e4;border-radius:6px}
.tabs button.active{background:#1d4ed8;color:#fff;border-color:#1d4ed8}
</style></head><body>
<h1>热条周期脉冲试验 · 批算 API 与热胀修正 API（C++ 求解库）</h1>
<p>原批算端点 <code>POST /api/v1/batch</code>（最多 32 组，字段
<code>period</code> / <code>on_time</code> / <code>limit</code>）。
热胀修正端点 <code>POST /api/v1/correction</code>：输入周期、通电时长、
最多 32 段标距（每段两端位置 + 一轮 2000 个总伸长读数）与可选最多 32 笔
<code>x=1/4</code> 测温闭区间记录；热源强度 S∈[0.8,1.2] 整轮共用，
返回逐段扣除热胀后机械伸长峰峰值的可达最小/最大值。</p>

<div class="tabs">
  <button id="tab-batch" class="active" onclick="showTab('batch')">温度批算 /batch</button>
  <button id="tab-corr" onclick="showTab('corr')">热胀修正 /correction</button>
</div>

<section id="panel-batch">
<textarea id="req">{"groups":[
  {"period":0.1,"on_time":0.03,"limit":0.009}
]}</textarea><br>
<button onclick="runBatch()">提交批算</button>
<pre id="out-batch">结果将显示在这里…</pre>
</section>

<section id="panel-corr" style="display:none">
<textarea id="req-corr">{"period":0.1,"on_time":0.03,"segments":[
  {"x0":0.0,"x1":1.0,"readings":[0]}
]}</textarea><br>
<button onclick="fillCanonical()">填入题给样例（全条标距 + 2000 个零读数）</button>
<button onclick="runCorrection()">提交热胀修正</button>
<pre id="out-corr">结果将显示在这里…</pre>
</section>

<script>
function showTab(name){
  document.getElementById('panel-batch').style.display = name==='batch'?'block':'none';
  document.getElementById('panel-corr').style.display = name==='corr'?'block':'none';
  document.getElementById('tab-batch').classList.toggle('active', name==='batch');
  document.getElementById('tab-corr').classList.toggle('active', name==='corr');
}
function fillCanonical(){
  const zeros = new Array(2000).fill(0);
  document.getElementById('req-corr').value = JSON.stringify({
    period:0.1, on_time:0.03,
    segments:[{x0:0.0, x1:1.0, readings:zeros}]
  }, null, 1);
}
async function postJson(url, body, outId){
  const out = document.getElementById(outId);
  out.textContent = '计算中…';
  try{
    const r = await fetch(url,{method:'POST',headers:{'Content-Type':'application/json'},body});
    const t = await r.text();
    let j; try{ j=JSON.parse(t);}catch(e){ out.textContent=t; return; }
    out.textContent = 'HTTP '+r.status+'\n'+JSON.stringify(j,null,2);
  }catch(e){ out.textContent='请求失败: '+e; }
}
function runBatch(){
  postJson('/api/v1/batch', document.getElementById('req').value, 'out-batch');
}
function runCorrection(){
  let body = document.getElementById('req-corr').value;
  // Convenience: a placeholder "[0]" readings array is expanded to 2000 zeros
  // when the user has not used the fill button.
  try{
    const j = JSON.parse(body);
    if (j && Array.isArray(j.segments)){
      for (const s of j.segments){
        if (Array.isArray(s.readings) && s.readings.length===1 && s.readings[0]===0)
          s.readings = new Array(2000).fill(0);
      }
      body = JSON.stringify(j);
    }
  }catch(e){}
  postJson('/api/v1/correction', body, 'out-corr');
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
    bool expect_continue = false;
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
        for (char& c : value) c = static_cast<char>(::tolower(static_cast<unsigned char>(c)));
        if (name == "content-length") content_length = std::strtol(value.c_str(), nullptr, 10);
        if (name == "expect" && value.find("100-continue") != std::string::npos)
            expect_continue = true;
    }
    if (content_length < 0 || content_length > 16 * 1024 * 1024) {
        send_http(cfd, 400, "application/json",
                  minjson::dump(error_json("invalid Content-Length", "bad_request")));
        return;
    }
    // Acknowledge "Expect: 100-continue" (used by curl for large POSTs) so
    // the client sends the body immediately instead of waiting ~1 s.
    if (expect_continue && content_length > 0)
        send_all(cfd, "HTTP/1.1 100 Continue\r\n\r\n");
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
        endpoints.array.emplace_back(Value("POST /api/v1/correction"));
        endpoints.array.emplace_back(Value(
            "POST /api/v1/correct (thermal-expansion correction aliases)"));
        endpoints.array.emplace_back(Value("GET /healthz"));
        v.object.emplace_back("endpoints", std::move(endpoints));
        v.object.emplace_back("schema", Value(
            "{\"groups\":[{\"period\":0.1,\"on_time\":0.03,\"limit\":0.009}]}"));
        v.object.emplace_back("correction_schema", Value(
            "{\"period\":0.1,\"on_time\":0.03,\"segments\":[{\"x0\":0,"
            "\"x1\":1,\"readings\":[0,...2000]}],"
            "\"temperature_records\":[{\"phase_index\":809,"
            "\"rise_low\":0.009,\"rise_high\":0.0095}]}"));
        send_http(cfd, 200, "application/json", minjson::dump(v));
        return;
    }

    const bool correction_path =
        path == "/api/v1/correction" || path == "/api/v1/correct" ||
        path == "/api/v1/correction/solve" || path == "/api/v1/correct/solve" ||
        path == "/api/v1/thermal-correction" ||
        path == "/api/v1/thermal_correction" ||
        path == "/api/v1/thermal-correction/solve" ||
        path == "/api/v1/thermal-expansion-correction" ||
        path == "/api/v1/thermal_expansion_correction" ||
        path == "/api/v1/expansion-correction" ||
        path == "/api/v1/expansion_correction" ||
        path == "/api/v1/expansion" || path == "/api/v1/expand" ||
        path == "/api/v1/elongation-correction" ||
        path == "/api/v1/thermal-expansion" ||
        path == "/api/v1/thermal_expansion" ||
        path == "/api/correction" || path == "/api/correct" ||
        path == "/api/correction/solve" ||
        path == "/api/thermal-correction" || path == "/api/expansion" ||
        path == "/correction" || path == "/correct" || path == "/expand" ||
        path == "/correction/solve";
    if (method == "POST" && correction_path) {
        int status = 200;
        std::string resp = correction_api::solve_correction_body(body, status);
        send_http(cfd, status, "application/json", resp);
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

int cmd_correct(int argc, char** argv) {
    std::string body;
    if (argc >= 2) {
        std::ifstream f(argv[1], std::ios::binary);
        if (!f) {
            std::cerr << "cannot open correction request file: " << argv[1]
                      << "\n";
            return 2;
        }
        std::ostringstream ss;
        ss << f.rdbuf();
        body = ss.str();
    } else {
        body = read_all_stdin();
    }
    int status = 200;
    std::string resp = correction_api::solve_correction_body(body, status);
    std::cout << resp << "\n";
    // Domain contradictions are HTTP/CLI success with ok=false in the body;
    // only malformed requests map to exit code 1.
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

    // 6. Thermal-expansion correction: the task's canonical numeric case.
    {
        CorrectionRequest creq;
        creq.period = 0.1;
        creq.on_time = 0.03;
        GaugeSegment full;
        full.x0 = 0.0;
        full.x1 = 1.0;
        full.readings.assign(kCorrectionPhaseCount, 0.0);
        creq.segments.push_back(full);
        CorrectionResult cr = solve_correction(creq);
        check(cr.ok && !cr.contradiction, "correction canonical solves");
        if (cr.ok && !cr.segments.empty()) {
            const SegmentCorrection& s = cr.segments[0];
            check(std::fabs(s.pp_min - 0.00361490) <= 1e-7,
                  "correction canonical pp_min within 1e-7 of 0.00361490 (" +
                      std::to_string(s.pp_min) + ")");
            check(std::fabs(s.pp_max - 0.00542235) <= 1e-7,
                  "correction canonical pp_max within 1e-7 of 0.00542235 (" +
                      std::to_string(s.pp_max) + ")");
        }
        // Contradiction path through the same core.
        CorrectionRequest conflict_req = creq;
        TemperatureRecord bad;
        bad.phase_index = 809;
        bad.rise_low = 0.0001;
        bad.rise_high = 0.0002;
        conflict_req.temperature_records.push_back(bad);
        CorrectionResult cc = solve_correction(conflict_req);
        check(cc.contradiction && cc.code == "temperature_conflict",
              "correction temperature contradiction detected");

        // 32-segment correction budget.
        CorrectionRequest big;
        big.period = 0.1;
        big.on_time = 0.03;
        for (int i = 0; i < kMaxCorrectionSegments; ++i) {
            GaugeSegment g;
            g.x0 = static_cast<double>(i) / 32.0;
            g.x1 = static_cast<double>(i + 1) / 32.0;
            g.readings.assign(kCorrectionPhaseCount,
                              0.001 * std::sin(0.01 * i));
            big.segments.push_back(g);
        }
        CorrectionResult br2 = solve_correction(big);
        check(br2.ok && br2.segments.size() == kMaxCorrectionSegments,
              "32-segment correction solves");
        check(br2.solve_cpu_seconds <= 1.0,
              "32-segment correction CPU " +
                  std::to_string(br2.solve_cpu_seconds) + " s <= 1.0 s");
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
        if (cmd == "correct" || cmd == "correction")
            return cmd_correct(argc - 1, argv + 1);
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
                   "  thermal-batch correct [correction.json]  (thermal-expansion "
                   "correction; stdin if omitted)\n"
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
