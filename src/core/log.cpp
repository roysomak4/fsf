#include "core/log.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fcntl.h>
#include <mutex>
#include <set>
#include <spawn.h>
#include <strings.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

#include "core/common.hpp"
#include "core/progress.hpp"

extern char** environ;

namespace fsf {
namespace {

std::mutex g_log_mu;
int g_log_fd = -1, g_cmds_fd = -1;
bool g_owner = false;
int g_depth = 0;                  // nesting in cmds.txt: 0 in the owner, 1 in what it starts, ...
std::string g_log_path;
off_t g_scan_offset = 0;          // owner: fsf.log read up to here for children's warnings
std::set<std::string> g_shown;    // owner: warnings already on the terminal

std::string vformat(const char* fmt, va_list ap) {
    va_list ap2;
    va_copy(ap2, ap);
    char small[1024];
    const int n = std::vsnprintf(small, sizeof small, fmt, ap);
    std::string s;
    if (n >= 0 && size_t(n) < sizeof small) {
        s.assign(small, size_t(n));
    } else if (n >= 0) {
        s.resize(size_t(n) + 1);
        std::vsnprintf(s.data(), s.size(), fmt, ap2);
        s.resize(size_t(n));
    }
    va_end(ap2);
    return s;
}

// Without leading blank lines and tabs or trailing whitespace.
std::string tidy(std::string s) {
    size_t b = 0;
    while (b < s.size() && (s[b] == '\n' || s[b] == '\t' || s[b] == ' ' || s[b] == '\r')) b++;
    size_t e = s.size();
    while (e > b && (s[e - 1] == '\n' || s[e - 1] == '\t' || s[e - 1] == ' ' || s[e - 1] == '\r')) e--;
    return s.substr(b, e - b);
}

void write_all(int fd, const std::string& s) {
    const char* p = s.data();
    size_t left = s.size();
    while (left > 0) {
        const ssize_t w = ::write(fd, p, left);
        if (w < 0) { if (errno == EINTR) continue; return; }
        p += w;
        left -= size_t(w);
    }
}

// True if fd 2 is the log file itself (an fsf child whose stderr the owner sent to fsf.log).
bool stderr_is_log() {
    if (g_log_fd < 0) return false;
    struct stat a, b;
    return ::fstat(2, &a) == 0 && ::fstat(g_log_fd, &b) == 0 && a.st_dev == b.st_dev && a.st_ino == b.st_ino;
}

bool color_stderr() { return ::isatty(2) && std::getenv("NO_COLOR") == nullptr; }

std::string now_stamp(time_t t) {
    struct tm tm;
    ::localtime_r(&t, &tm);
    char buf[32];
    std::strftime(buf, sizeof buf, "%Y-%m-%d %H:%M:%S", &tm);
    return buf;
}

// Puts a warning on the terminal: above the live step lines if there are some, else on stderr.
void show_warning(const std::string& text) {
    if (!g_shown.insert(text).second) return;
    if (progress_print_above("warning: " + text + "\n")) return;
    std::fflush(stdout);
    const bool c = color_stderr();
    std::fprintf(stderr, "%swarning:%s %s\n", c ? "\033[33m" : "", c ? "\033[0m" : "", text.c_str());
    std::fflush(stderr);
}

// Drops a leading "Error," / "ERROR:" (the Perl's style) from a message that gets "error: ".
std::string strip_error_word(std::string s) {
    s = tidy(s);
    if (s.size() >= 5 && strncasecmp(s.c_str(), "error", 5) == 0) {
        size_t i = 5;
        if (i < s.size() && (s[i] == ',' || s[i] == ':')) i++;
        else if (i < s.size() && s[i] != ' ') return s;
        while (i < s.size() && s[i] == ' ') i++;
        s = s.substr(i);
    }
    return s;
}

[[noreturn]] void fail(const std::string& message, const std::string& tail) {
    if (void (*hook)() = g_before_die) { g_before_die = nullptr; hook(); }
    std::fflush(stdout);
    const std::string line = "error: " + message + "\n";
    if (g_log_fd >= 0) write_all(g_log_fd, line);
    if (!stderr_is_log()) {
        const bool c = color_stderr();
        std::string out = std::string(c ? "\033[31merror:\033[0m " : "error: ") + message + "\n" + tail;
        if (g_owner) out += "details: " + g_log_path + "\n";
        std::fputs(out.c_str(), stderr);
    }
    std::exit(1);
}

}  // namespace

void (*g_before_die)() = nullptr;

void die(const char* fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    std::string msg = vformat(fmt, ap);
    va_end(ap);
    fail(strip_error_word(msg), "");
}

void die_child(const std::string& what, int rc) {
    // The failed command's own output: its last lines in fsf.log, after the "$ <command>" line.
    std::string tail;
    if (g_owner) {
        std::string t = log_tail(200);
        const size_t cmd = t.rfind("\n$ ");
        if (cmd != std::string::npos) t = t.substr(t.find('\n', cmd + 1) == std::string::npos ? t.size() : t.find('\n', cmd + 1) + 1);
        else if (t.compare(0, 2, "$ ") == 0) t = t.find('\n') == std::string::npos ? "" : t.substr(t.find('\n') + 1);
        std::vector<std::string> lines;
        size_t s = 0;
        while (s < t.size()) {
            size_t e = t.find('\n', s);
            if (e == std::string::npos) e = t.size();
            std::string l = t.substr(s, e - s);
            if (l.size() > 160) l = l.substr(0, 157) + "...";
            if (!l.empty()) lines.push_back(l);
            s = e + 1;
        }
        const size_t from = lines.size() > 10 ? lines.size() - 10 : 0;
        if (from < lines.size()) tail = "last lines of its output:\n";
        for (size_t i = from; i < lines.size(); i++) tail += "    " + lines[i] + "\n";
    }
    fail(what + " failed (exit " + std::to_string(rc) + ")", tail);
}

void log_open(const std::string& dir, const std::string& command_line, const char* log_name, bool cmds) {
    std::lock_guard<std::mutex> lock(g_log_mu);
    g_log_path = dir + "/" + log_name;
    g_log_fd = ::open(g_log_path.c_str(), O_WRONLY | O_CREAT | O_APPEND | O_CLOEXEC, 0644);
    if (g_log_fd < 0) { g_log_path.clear(); die("cannot write %s/%s: %s", dir.c_str(), log_name, std::strerror(errno)); }
    struct stat st;
    g_scan_offset = ::fstat(g_log_fd, &st) == 0 ? st.st_size : 0;
    g_owner = true;
    const std::string stamp = now_stamp(std::time(nullptr));
    write_all(g_log_fd, (g_scan_offset > 0 ? "\n" : "") + std::string("==== ") + stamp + "  " + command_line + "\n");
    ::setenv("FSF_LOG", g_log_path.c_str(), 1);
    if (cmds) {
        const std::string cmds_path = dir + "/cmds.txt";
        g_cmds_fd = ::open(cmds_path.c_str(), O_WRONLY | O_CREAT | O_APPEND | O_CLOEXEC, 0644);
        if (g_cmds_fd < 0) die("cannot write %s: %s", cmds_path.c_str(), std::strerror(errno));
        write_all(g_cmds_fd, "# " + stamp + "  started\n" + command_line + "\n\n");
        ::setenv("FSF_CMDS", cmds_path.c_str(), 1);
    } else {
        ::unsetenv("FSF_CMDS");
    }
}

void log_init_from_env() {
    const char* log = std::getenv("FSF_LOG");
    if (!log || !*log) return;
    g_log_path = log;
    g_log_fd = ::open(log, O_WRONLY | O_APPEND | O_CLOEXEC);
    if (g_log_fd < 0) { g_log_path.clear(); return; }
    if (const char* c = std::getenv("FSF_CMDS"); c && *c) g_cmds_fd = ::open(c, O_WRONLY | O_APPEND | O_CLOEXEC);
    if (const char* d = std::getenv("FSF_DEPTH"); d && *d) g_depth = std::atoi(d);
}

bool log_is_open() { return g_log_fd >= 0; }
bool log_owner() { return g_owner; }
const std::string& log_path() { return g_log_path; }

void note(const char* fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    const std::string s = tidy(vformat(fmt, ap));
    va_end(ap);
    if (g_log_fd >= 0) { write_all(g_log_fd, s + "\n"); return; }
    std::fprintf(stderr, "%s\n", s.c_str());
}

void warn(const char* fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    const std::string s = tidy(vformat(fmt, ap));
    va_end(ap);
    std::lock_guard<std::mutex> lock(g_log_mu);
    if (g_log_fd >= 0) write_all(g_log_fd, "warning: " + s + "\n");
    if (g_log_fd >= 0 && !g_owner) return;   // an fsf child: the owner shows it
    show_warning(s);
}

void log_show_child_warnings() {
    std::lock_guard<std::mutex> lock(g_log_mu);
    if (!g_owner || g_log_fd < 0) return;
    const int fd = ::open(g_log_path.c_str(), O_RDONLY | O_CLOEXEC);
    if (fd < 0) return;
    std::string text;
    char buf[65536];
    ssize_t n;
    off_t off = g_scan_offset;
    while ((n = ::pread(fd, buf, sizeof buf, off)) > 0) { text.append(buf, size_t(n)); off += n; }
    ::close(fd);
    const size_t last_nl = text.rfind('\n');
    if (last_nl == std::string::npos) return;
    g_scan_offset += off_t(last_nl + 1);
    size_t s = 0;
    while (s <= last_nl) {
        const size_t e = text.find('\n', s);
        if (text.compare(s, 9, "warning: ") == 0) show_warning(text.substr(s + 9, e - s - 9));
        s = e + 1;
    }
}

std::string log_tail(int n) {
    if (g_log_path.empty()) return "";
    const int fd = ::open(g_log_path.c_str(), O_RDONLY | O_CLOEXEC);
    if (fd < 0) return "";
    struct stat st;
    if (::fstat(fd, &st) != 0) { ::close(fd); return ""; }
    const off_t want = std::min<off_t>(st.st_size, 16384);
    std::string text(size_t(want), '\0');
    const ssize_t r = ::pread(fd, text.data(), size_t(want), st.st_size - want);
    ::close(fd);
    text.resize(r > 0 ? size_t(r) : 0);
    while (!text.empty() && text.back() == '\n') text.pop_back();
    size_t pos = text.size();
    for (int i = 0; i < n && pos != std::string::npos && pos > 0; i++) pos = text.rfind('\n', pos - 1);
    return pos == std::string::npos ? text : text.substr(pos + 1);
}

void log_cmd(const std::string& cmd, int rc, double secs, const char* how) {
    if (g_cmds_fd < 0) return;
    const std::string ind(size_t(2 * g_depth), ' ');
    const time_t start = std::time(nullptr) - time_t(secs);
    std::string head = ind + "# " + now_stamp(start) + "  ";
    if (how) head += how;
    else head += "exit " + std::to_string(rc) + "  " + format_duration(secs);
    write_all(g_cmds_fd, head + "\n" + ind + cmd + "\n\n");
}

int run_logged(const char* shell, const std::string& cmd) {
    if (g_owner && g_log_fd >= 0) write_all(g_log_fd, "$ " + cmd + "\n");
    posix_spawn_file_actions_t fa;
    posix_spawn_file_actions_init(&fa);
    if (g_owner && g_log_fd >= 0) {
        posix_spawn_file_actions_adddup2(&fa, g_log_fd, 1);
        posix_spawn_file_actions_adddup2(&fa, g_log_fd, 2);
    }
    const char* argv[] = {shell, "-c", cmd.c_str(), nullptr};
    std::fflush(stdout);
    std::fflush(stderr);
    // cmds.txt: the command when it starts, its exit status and time when it ends, so what it runs
    // itself (fsf inspect's steps) comes in between, indented.
    const std::string ind(size_t(2 * g_depth), ' ');
    if (g_cmds_fd >= 0) write_all(g_cmds_fd, ind + "# " + now_stamp(std::time(nullptr)) + "\n" + ind + cmd + "\n");
    ::setenv("FSF_DEPTH", std::to_string(g_depth + 1).c_str(), 1);
    const auto t0 = std::chrono::steady_clock::now();
    pid_t pid;
    const int err = posix_spawn(&pid, shell, &fa, nullptr, const_cast<char**>(argv), environ);
    posix_spawn_file_actions_destroy(&fa);
    ::setenv("FSF_DEPTH", std::to_string(g_depth).c_str(), 1);
    if (err != 0) die("cannot run %s: %s", shell, std::strerror(err));
    int status = 0;
    while (waitpid(pid, &status, 0) < 0)
        if (errno != EINTR) die("waitpid: %s", std::strerror(errno));
    const int rc = WIFEXITED(status) ? WEXITSTATUS(status) : 128 + WTERMSIG(status);
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (g_cmds_fd >= 0) write_all(g_cmds_fd, ind + "# exit " + std::to_string(rc) + "  " + format_duration(secs) + "\n\n");
    log_show_child_warnings();
    return rc;
}

std::string format_duration(double secs) {
    char buf[32];
    if (secs < 59.95) {
        std::snprintf(buf, sizeof buf, "%.1fs", secs < 0 ? 0.0 : secs);
    } else if (secs < 3599.5) {
        const long s = std::lround(secs);
        std::snprintf(buf, sizeof buf, "%ldm %02lds", s / 60, s % 60);
    } else {
        const long m = std::lround(secs / 60);
        std::snprintf(buf, sizeof buf, "%ldh %02ldm", m / 60, m % 60);
    }
    return buf;
}

std::string with_commas(long long n) {
    std::string d = std::to_string(n < 0 ? -n : n), out;
    for (size_t i = 0; i < d.size(); i++) {
        if (i && (d.size() - i) % 3 == 0) out += ',';
        out += d[i];
    }
    return n < 0 ? "-" + out : out;
}

std::string shell_quote(const std::string& s) {
    bool plain = !s.empty();
    for (char c : s)
        if (!(std::isalnum(static_cast<unsigned char>(c)) || std::strchr("/._-+,:=@%^", c))) plain = false;
    if (plain) return s;
    std::string o = "'";
    for (char c : s) { if (c == '\'') o += "'\\''"; else o += c; }
    return o + "'";
}

std::string shell_join(const std::vector<std::string>& args) {
    std::string out;
    for (const std::string& a : args) out += (out.empty() ? "" : " ") + shell_quote(a);
    return out;
}

}  // namespace fsf
