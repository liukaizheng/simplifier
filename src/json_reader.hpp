#pragma once
// Small typed cursor for Facet V1. Consume arrays element by element rather
// than materializing a JSON object tree for millions of identical blank faces.
#include <charconv>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

namespace fm::detail::json {
inline std::size_t utf16_length(std::string_view s) {
    std::size_t units = 0;
    for (std::size_t i = 0; i < s.size();) {
        unsigned c = static_cast<unsigned char>(s[i++]);
        if (c < 128) {
            ++units;
            continue;
        }
        unsigned n = c < 0xe0 ? 1 : c < 0xf0 ? 2 : 3;
        if (c < 0xc2 || c > 0xf4 || s.size() - i < n) {
            throw std::invalid_argument("invalid UTF-8 in JSON string");
        }
        unsigned cp = c & (0x7f >> (n + 1));
        for (unsigned j = 0; j < n; ++j) {
            unsigned tail = static_cast<unsigned char>(s[i++]);
            if ((tail & 0xc0) != 0x80) {
                throw std::invalid_argument("invalid UTF-8 continuation");
            }
            cp = (cp << 6) | (tail & 63);
        }
        if ((n == 2 && cp < 0x800) || (n == 3 && cp < 0x10000) ||
            (cp >= 0xd800 && cp <= 0xdfff) || cp > 0x10ffff) {
            throw std::invalid_argument("invalid Unicode scalar");
        }
        units += n == 3 ? 2 : 1;
    }
    return units;
}
class Reader {
    std::string_view s;
    std::size_t i = 0;
    char peek() const { return i < s.size() ? s[i] : '\0'; }
    void space() {
        while (peek() == ' ' || peek() == '\n' || peek() == '\r' ||
               peek() == '\t') {
            ++i;
        }
    }
    unsigned hex4() {
        unsigned n = 0;
        for (int j = 0; j < 4; ++j) {
            char c = peek();
            if (c >= '0' && c <= '9') {
                n = n * 16 + (c - '0');
            } else if ((c >= 'a' && c <= 'f') || (c >= 'A' && c <= 'F')) {
                n = n * 16 + ((c | 32) - 'a' + 10);
            } else {
                fail("invalid Unicode escape");
            }
            ++i;
        }
        return n;
    }
    void unicode(std::string& out) {
        unsigned cp = hex4();
        if (cp >= 0xd800 && cp <= 0xdbff) {
            if (s.substr(i, 2) != "\\u") {
                fail("missing low surrogate");
            }
            i += 2;
            unsigned low = hex4();
            if (low < 0xdc00 || low > 0xdfff) {
                fail("invalid low surrogate");
            }
            cp = 0x10000 + ((cp - 0xd800) << 10) + low - 0xdc00;
        } else if (cp >= 0xdc00 && cp <= 0xdfff) {
            fail("unpaired low surrogate");
        }
        if (cp < 128) {
            out += static_cast<char>(cp);
        } else {
            int n = cp < 0x800 ? 1 : cp < 0x10000 ? 2 : 3;
            out += static_cast<char>((n == 1   ? 0xc0
                                      : n == 2 ? 0xe0
                                               : 0xf0) |
                                     (cp >> (6 * n)));
            while (n) {
                out += static_cast<char>(0x80 | ((cp >> (6 * --n)) & 63));
            }
        }
    }
    static bool digit(char c) { return c >= '0' && c <= '9'; }
    void digits() {
        if (!digit(peek())) {
            fail("expected digit");
        }
        do {
            ++i;
        } while (digit(peek()));
    }
    std::string_view number_token() {
        space();
        const auto start = i;
        if (peek() == '-') {
            ++i;
        }
        if (peek() == '0') {
            ++i;
        } else {
            digits();
        }
        if (peek() == '.') {
            ++i;
            digits();
        }
        if (peek() == 'e' || peek() == 'E') {
            ++i;
            if (peek() == '+' || peek() == '-') {
                ++i;
            }
            digits();
        }
        return s.substr(start, i - start);
    }

public:
    explicit Reader(std::string_view text) : s(text) {}
    [[noreturn]] void fail(const std::string& msg) const {
        throw std::runtime_error("JSON byte " + std::to_string(i) + ": " + msg);
    }
    bool take(char c) {
        space();
        if (peek() != c) {
            return false;
        }
        ++i;
        return true;
    }
    void expect(char c) {
        if (!take(c)) {
            fail(std::string("expected '") + c + "'");
        }
    }
    std::string string() {
        expect('"');
        std::string out;
        for (;;) {
            char c = peek();
            if (static_cast<unsigned char>(c) < 32) {
                fail("unterminated string or unescaped control character");
            }
            ++i;
            if (c == '"') {
                utf16_length(out);
                return out;
            }
            if (c != '\\') {
                out += c;
                continue;
            }
            char esc = peek();
            ++i;
            switch (esc) {
            case '"':
            case '\\':
            case '/':
                out += esc;
                break;
            case 'b':
                out += '\b';
                break;
            case 'f':
                out += '\f';
                break;
            case 'n':
                out += '\n';
                break;
            case 'r':
                out += '\r';
                break;
            case 't':
                out += '\t';
                break;
            case 'u':
                unicode(out);
                break;
            default:
                fail("invalid string escape");
            }
        }
    }
    double number() {
        auto text = number_token();
        const auto end = text.data() + text.size();
        double n;
        auto r = std::from_chars(text.data(), end, n);
        if (r.ec != std::errc{} || r.ptr != end || !std::isfinite(n)) {
            fail("expected representable finite number");
        }
        return n;
    }
    std::size_t unsigned_integer() {
        auto text = number_token();
        const auto end = text.data() + text.size();
        constexpr auto error = "expected a representable nonnegative integer";
        constexpr auto max = std::numeric_limits<std::size_t>::max();
        std::size_t n = 0;
        auto r = std::from_chars(text.data(), end, n);
        if (r.ptr == end) {
            if (r.ec != std::errc{}) {
                fail(error);
            }
            return n;
        }

        // Preserve integral decimal/exponent spellings without rounding
        // through double (which loses integer precision on 64-bit platforms).
        const auto e = text.find_first_of("eE");
        const bool negative = text.front() == '-';
        auto digits = text.substr(0, e);
        digits.remove_prefix(negative);
        const auto last = digits.find_last_not_of("0.");
        if (last == digits.npos) {
            return 0; // includes -0
        }
        if (negative) {
            fail(error);
        }
        const auto dot = digits.find('.');
        auto whole = dot == digits.npos ? digits.size() : dot;
        if (e != text.npos) {
            auto exp = text.substr(e + 1);
            const bool down = exp.front() == '-';
            exp.remove_prefix(down || exp.front() == '+');
            std::size_t shift;
            if (std::from_chars(exp.data(), end, shift).ec != std::errc{} ||
                shift > (down ? whole : max - whole)) {
                fail(error);
            }
            whole = down ? whole - shift : whole + shift;
        }
        const auto used = last + 1 - (dot < last); // digit count without '.'
        if (whole < used ||
            whole - used > std::numeric_limits<std::size_t>::digits10) {
            fail(error);
        }
        n = 0;
        const auto append = [&](std::size_t digit) {
            if (n > (max - digit) / 10) {
                fail(error);
            }
            n = 10 * n + digit;
        };
        for (char c : digits.substr(0, last + 1)) {
            if (c != '.') {
                append(c - '0');
            }
        }
        for (auto zeros = whole - used; zeros != 0; --zeros) {
            append(0);
        }
        return n;
    }
    template <class Fn> void array(Fn element) {
        expect('[');
        if (!take(']')) {
            do {
                element();
            } while (take(','));
            expect(']');
        }
    }
    template <class Fn> void object(Fn member) {
        expect('{');
        if (!take('}')) {
            do {
                auto key = string();
                expect(':');
                member(key);
            } while (take(','));
            expect('}');
        }
    }
    void skip(unsigned depth = 0) {
        if (depth > 128) {
            fail("too much nesting in unknown field");
        }
        space();
        switch (peek()) {
        case '[':
            array([&] { skip(depth + 1); });
            return;
        case '{':
            object([&](const auto&) { skip(depth + 1); });
            return;
        case '"':
            string();
            return;
        default:
            for (std::string_view literal : {"null", "false", "true"}) {
                if (s.substr(i, literal.size()) == literal) {
                    i += literal.size();
                    return;
                }
            }
            number();
        }
    }
    void finish() {
        space();
        if (i != s.size()) {
            fail("unexpected trailing data");
        }
    }
};
} // namespace fm::detail::json
