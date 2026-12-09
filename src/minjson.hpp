/*
 * minjson.hpp — tiny, dependency-free JSON parser/serializer for the
 * thermal-batch service and CLI.  Supports the subset needed by the API
 * (objects, arrays, strings, numbers, true/false/null) with strict enough
 * error reporting.  Not a general-purpose JSON library.
 */
#ifndef THERMAL_BATCH_MINJSON_HPP
#define THERMAL_BATCH_MINJSON_HPP

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace minjson {

struct Value {
    enum Type { Null, Bool, Number, String, Array, Object } type = Null;

    bool boolean = false;
    double number = 0.0;
    std::string string;
    std::vector<Value> array;
    std::vector<std::pair<std::string, Value>> object;

    Value() = default;
    explicit Value(Type t) : type(t) {}
    explicit Value(bool b) : type(Bool), boolean(b) {}
    explicit Value(double n) : type(Number), number(n) {}
    explicit Value(int n) : type(Number), number(static_cast<double>(n)) {}
    explicit Value(long long n) : type(Number), number(static_cast<double>(n)) {}
    explicit Value(const char* s) : type(String), string(s) {}
    explicit Value(std::string s) : type(String), string(std::move(s)) {}

    bool is(Type t) const { return type == t; }

    const Value* find(const std::string& key) const {
        if (type != Object) return nullptr;
        for (const auto& kv : object) {
            if (kv.first == key) return &kv.second;
        }
        return nullptr;
    }

    // Find the first key present in `keys`; returns nullptr if none.
    const Value* find_any(const std::vector<std::string>& keys) const {
        if (type != Object) return nullptr;
        for (const auto& k : keys) {
            if (const Value* v = find(k)) return v;
        }
        return nullptr;
    }

    double as_number(double fallback = 0.0) const {
        if (type == Number) return number;
        if (type == Bool) return boolean ? 1.0 : 0.0;
        if (type == String) {
            char* end = nullptr;
            double v = std::strtod(string.c_str(), &end);
            if (end != string.c_str() && std::isfinite(v)) return v;
        }
        return fallback;
    }

    std::string as_string() const {
        if (type == String) return string;
        if (type == Number) {
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%.17g", number);
            return buf;
        }
        if (type == Bool) return boolean ? "true" : "false";
        return "";
    }
};

class Parser {
public:
    explicit Parser(const std::string& text) : s_(text) {}

    bool parse(Value& out, std::string& error) {
        skip_ws();
        if (!parse_value(out)) {
            error = "JSON parse error at offset " + std::to_string(pos_) +
                    ": " + err_;
            return false;
        }
        skip_ws();
        if (pos_ != s_.size()) {
            error = "JSON parse error: trailing data at offset " +
                    std::to_string(pos_);
            return false;
        }
        return true;
    }

private:
    const std::string& s_;
    size_t pos_ = 0;
    std::string err_;

    char peek() const { return pos_ < s_.size() ? s_[pos_] : '\0'; }
    char get() { return pos_ < s_.size() ? s_[pos_++] : '\0'; }

    void skip_ws() {
        while (pos_ < s_.size()) {
            char c = s_[pos_];
            if (c == ' ' || c == '\t' || c == '\n' || c == '\r') ++pos_;
            else break;
        }
    }

    bool parse_value(Value& v) {
        skip_ws();
        if (pos_ >= s_.size()) { err_ = "unexpected end of input"; return false; }
        char c = peek();
        switch (c) {
            case '{': return parse_object(v);
            case '[': return parse_array(v);
            case '"': {
                std::string str;
                if (!parse_string(str)) return false;
                v = Value(std::move(str));
                return true;
            }
            case 't': case 'f': return parse_bool(v);
            case 'n': return parse_null(v);
            default: return parse_number(v);
        }
    }

    bool parse_object(Value& v) {
        get();  // '{'
        v.type = Value::Object;
        skip_ws();
        if (peek() == '}') { get(); return true; }
        while (true) {
            skip_ws();
            if (peek() != '"') { err_ = "expected string key"; return false; }
            std::string key;
            if (!parse_string(key)) return false;
            skip_ws();
            if (get() != ':') { err_ = "expected ':' after object key"; return false; }
            Value val;
            if (!parse_value(val)) return false;
            v.object.emplace_back(std::move(key), std::move(val));
            skip_ws();
            char c = get();
            if (c == ',') continue;
            if (c == '}') return true;
            err_ = "expected ',' or '}' in object";
            return false;
        }
    }

    bool parse_array(Value& v) {
        get();  // '['
        v.type = Value::Array;
        skip_ws();
        if (peek() == ']') { get(); return true; }
        while (true) {
            Value val;
            if (!parse_value(val)) return false;
            v.array.push_back(std::move(val));
            skip_ws();
            char c = get();
            if (c == ',') continue;
            if (c == ']') return true;
            err_ = "expected ',' or ']' in array";
            return false;
        }
    }

    bool parse_string(std::string& out) {
        if (get() != '"') { err_ = "expected '\"'"; return false; }
        while (pos_ < s_.size()) {
            char c = get();
            if (c == '"') return true;
            if (c == '\\') {
                char e = get();
                switch (e) {
                    case '"': out.push_back('"'); break;
                    case '\\': out.push_back('\\'); break;
                    case '/': out.push_back('/'); break;
                    case 'b': out.push_back('\b'); break;
                    case 'f': out.push_back('\f'); break;
                    case 'n': out.push_back('\n'); break;
                    case 'r': out.push_back('\r'); break;
                    case 't': out.push_back('\t'); break;
                    case 'u': {
                        unsigned cp = 0;
                        for (int i = 0; i < 4; ++i) {
                            char h = get();
                            cp <<= 4;
                            if (h >= '0' && h <= '9') cp |= static_cast<unsigned>(h - '0');
                            else if (h >= 'a' && h <= 'f') cp |= static_cast<unsigned>(h - 'a' + 10);
                            else if (h >= 'A' && h <= 'F') cp |= static_cast<unsigned>(h - 'A' + 10);
                            else { err_ = "bad \\u escape"; return false; }
                        }
                        if (cp < 0x80) out.push_back(static_cast<char>(cp));
                        else if (cp < 0x800) {
                            out.push_back(static_cast<char>(0xC0 | (cp >> 6)));
                            out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
                        } else {
                            out.push_back(static_cast<char>(0xE0 | (cp >> 12)));
                            out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
                            out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
                        }
                        break;
                    }
                    default: err_ = "bad string escape"; return false;
                }
            } else {
                out.push_back(c);
            }
        }
        err_ = "unterminated string";
        return false;
    }

    bool parse_bool(Value& v) {
        if (s_.compare(pos_, 4, "true") == 0) {
            pos_ += 4; v = Value(true); return true;
        }
        if (s_.compare(pos_, 5, "false") == 0) {
            pos_ += 5; v = Value(false); return true;
        }
        err_ = "invalid literal"; return false;
    }

    bool parse_null(Value& v) {
        if (s_.compare(pos_, 4, "null") == 0) {
            pos_ += 4; v.type = Value::Null; return true;
        }
        err_ = "invalid literal"; return false;
    }

    bool parse_number(Value& v) {
        size_t start = pos_;
        if (peek() == '-' || peek() == '+') get();
        while (pos_ < s_.size()) {
            char c = peek();
            if ((c >= '0' && c <= '9') || c == '.' || c == 'e' || c == 'E' ||
                c == '+' || c == '-') {
                get();
            } else break;
        }
        std::string token = s_.substr(start, pos_ - start);
        char* end = nullptr;
        double d = std::strtod(token.c_str(), &end);
        if (end != token.c_str() + token.size() || !std::isfinite(d)) {
            err_ = "invalid number '" + token + "'";
            return false;
        }
        v = Value(d);
        return true;
    }
};

inline bool parse(const std::string& text, Value& out, std::string& error) {
    Parser p(text);
    return p.parse(out, error);
}

inline std::string escape_string(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 2);
    out.push_back('"');
    for (char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (static_cast<unsigned char>(c) < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x",
                                  static_cast<unsigned char>(c));
                    out += buf;
                } else {
                    out.push_back(c);
                }
        }
    }
    out.push_back('"');
    return out;
}

inline std::string dump(const Value& v) {
    std::string out;
    switch (v.type) {
        case Value::Null: out += "null"; break;
        case Value::Bool: out += v.boolean ? "true" : "false"; break;
        case Value::Number: {
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%.17g", v.number);
            out += buf;
            break;
        }
        case Value::String: out += escape_string(v.string); break;
        case Value::Array: {
            out.push_back('[');
            for (size_t i = 0; i < v.array.size(); ++i) {
                if (i) out.push_back(',');
                out += dump(v.array[i]);
            }
            out.push_back(']');
            break;
        }
        case Value::Object: {
            out.push_back('{');
            for (size_t i = 0; i < v.object.size(); ++i) {
                if (i) out.push_back(',');
                out += escape_string(v.object[i].first);
                out.push_back(':');
                out += dump(v.object[i].second);
            }
            out.push_back('}');
            break;
        }
    }
    return out;
}

}  // namespace minjson

#endif  // THERMAL_BATCH_MINJSON_HPP
