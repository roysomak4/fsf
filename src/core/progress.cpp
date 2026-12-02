#include "core/progress.hpp"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <condition_variable>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <string>
#include <thread>
#include <unistd.h>

#include "core/common.hpp"
#include "core/log.hpp"

namespace fsf {
namespace {

using Clock = std::chrono::steady_clock;

std::mutex g_mu;            // guards g_active and everything a live Progress draws
Progress* g_active = nullptr;

bool env_has(const char* name, const char* what) {
    const char* v = std::getenv(name);
    if (!v || !*v) return false;
    std::string s(v);
    for (char& c : s) c = char(std::tolower(static_cast<unsigned char>(c)));
    return s.find(what) != std::string::npos;
}

// The locale's character set, as setlocale() would pick it: the first of LC_ALL, LC_CTYPE, LANG
// that is set.
bool utf8_locale() {
    for (const char* name : {"LC_ALL", "LC_CTYPE", "LANG"}) {
        const char* v = std::getenv(name);
        if (v && *v) return env_has(name, "utf-8") || env_has(name, "utf8");
    }
    return false;
}

bool terminal() {
    if (!::isatty(1)) return false;
    const char* term = std::getenv("TERM");
    return term && *term && std::strcmp(term, "dumb") != 0;
}

}  // namespace

struct Progress::Impl {
    enum State { Waiting, Running, Done, Failed, Skipped };
    struct Step { std::string name; State state = Waiting; Clock::time_point t0, t1; std::string note; };
    std::vector<Step> steps;
    size_t width = 18;
    bool color = true, utf8 = true, drawn = false, stop = false;
    unsigned frame = 0;
    std::condition_variable cv;
    std::thread painter;

    const char* paint(const char* code) const { return color ? code : ""; }

    static double secs(Clock::time_point a, Clock::time_point b) { return std::chrono::duration<double>(b - a).count(); }

    // "  STAR alignment      6m 02s  note": name padded to the widest, time right-aligned.
    std::string text(const Step& s, const std::string& time) const {
        std::string out = s.name + std::string(width - s.name.size(), ' ');
        out += std::string(time.size() < 7 ? 7 - time.size() : 0, ' ') + time;
        return out;
    }

    std::string line(const Step& s, Clock::time_point now) const {
        static const char* const kSpinUtf8[] = {"\u280b", "\u2819", "\u2839", "\u2838", "\u283c", "\u2834", "\u2826", "\u2827", "\u2807", "\u280f"};
        static const char* const kSpinAscii[] = {"|", "/", "-", "\\"};
        std::string mark, time;
        switch (s.state) {
            case Waiting: mark = std::string(paint("\033[2m")) + (utf8 ? "\u00b7" : ".") + paint("\033[0m"); break;
            case Running:
                mark = std::string(paint("\033[36m")) + (utf8 ? kSpinUtf8[frame % 10] : kSpinAscii[frame % 4]) + paint("\033[0m");
                time = format_duration(secs(s.t0, now));
                break;
            case Skipped:
            case Done:
                mark = std::string(paint("\033[32m")) + (utf8 ? "\u2714" : "+") + paint("\033[0m");
                if (s.state == Done) time = format_duration(secs(s.t0, s.t1));
                break;
            case Failed:
                mark = std::string(paint("\033[31m")) + (utf8 ? "\u2718" : "x") + paint("\033[0m");
                time = format_duration(secs(s.t0, s.t1));
                break;
        }
        std::string out = "\r\033[K" + mark + " " + text(s, time);
        if (!s.note.empty()) out += std::string("   ") + paint(s.state == Failed ? "\033[31m" : "\033[2m") + s.note + paint("\033[0m");
        return out + "\n";
    }

    // Under g_mu. Moves to the top of the block (if drawn), prints `above`, then the block.
    void draw(const std::string& above) {
        std::string out;
        if (drawn) out += "\033[" + std::to_string(steps.size()) + "A\r\033[J";
        out += above;
        const Clock::time_point now = Clock::now();
        for (const Step& s : steps) out += line(s, now);
        std::fwrite(out.data(), 1, out.size(), stdout);
        std::fflush(stdout);
        drawn = true;
    }

    // Without a terminal: the step's one line, when it ends.
    void plain(const Step& s) const {
        std::string time = s.state == Skipped ? "" : format_duration(secs(s.t0, s.t1));
        std::string out = "  " + text(s, time);
        if (!s.note.empty()) out += "   " + s.note;
        std::fprintf(stdout, "%s\n", out.c_str());
        std::fflush(stdout);
    }
};

Progress::Progress(std::vector<std::string> names) : impl_(new Impl), live_(terminal()) {
    for (std::string& n : names) {
        impl_->width = std::max(impl_->width, n.size() + 2);
        Impl::Step s;
        s.name = std::move(n);
        impl_->steps.push_back(std::move(s));
    }
    impl_->color = std::getenv("NO_COLOR") == nullptr;
    impl_->utf8 = utf8_locale();
    std::lock_guard<std::mutex> lock(g_mu);
    g_active = this;
    if (!live_) {
        // Without a terminal a step prints its line when it ends; one cut short by an error ends here.
        g_before_die = [] {
            std::lock_guard<std::mutex> lk(g_mu);
            if (!g_active) return;
            for (Impl::Step& s : g_active->impl_->steps)
                if (s.state == Impl::Running) { s.state = Impl::Failed; s.t1 = Clock::now(); s.note = "failed"; g_active->impl_->plain(s); }
            g_active = nullptr;
        };
        return;
    }
    std::fputs("\033[?25l", stdout);   // hide the cursor while drawing
    impl_->draw("");
    g_before_die = [] {
        std::lock_guard<std::mutex> lk(g_mu);
        if (!g_active || !g_active->live_) return;
        Impl& m = *g_active->impl_;
        for (Impl::Step& s : m.steps)
            if (s.state == Impl::Running) { s.state = Impl::Failed; s.t1 = Clock::now(); s.note = "stopped"; }
        m.draw("");
        m.stop = true;
        std::fputs("\033[?25h", stdout);
        std::fflush(stdout);
        g_active = nullptr;
    };
    impl_->painter = std::thread([m = impl_] {
        std::unique_lock<std::mutex> lk(g_mu);
        while (!m->stop) {
            m->cv.wait_for(lk, std::chrono::milliseconds(100));
            if (m->stop) break;
            m->frame++;
            m->draw("");
        }
    });
}

Progress::~Progress() {
    {
        std::lock_guard<std::mutex> lock(g_mu);
        if (live_ && !impl_->stop) {
            impl_->stop = true;
            impl_->draw("");
            std::fputs("\033[?25h", stdout);
            std::fflush(stdout);
        }
        if (g_active == this) g_active = nullptr;
    }
    impl_->cv.notify_all();
    if (impl_->painter.joinable()) impl_->painter.join();
    g_before_die = nullptr;
    delete impl_;
}

void Progress::start(size_t i) {
    std::lock_guard<std::mutex> lock(g_mu);
    Impl::Step& s = impl_->steps[i];
    s.state = Impl::Running;
    s.t0 = Clock::now();
    if (live_ && !impl_->stop) impl_->draw("");
}

void Progress::done(size_t i, bool ok, const std::string& note) {
    std::lock_guard<std::mutex> lock(g_mu);
    Impl::Step& s = impl_->steps[i];
    s.state = ok ? Impl::Done : Impl::Failed;
    s.t1 = Clock::now();
    s.note = note;
    if (live_) { if (!impl_->stop) impl_->draw(""); }
    else impl_->plain(s);
}

void Progress::skip(size_t i, const std::string& note) {
    std::lock_guard<std::mutex> lock(g_mu);
    Impl::Step& s = impl_->steps[i];
    s.state = Impl::Skipped;
    s.t0 = s.t1 = Clock::now();
    s.note = note;
    if (live_) { if (!impl_->stop) impl_->draw(""); }
    else impl_->plain(s);
}

bool progress_print_above(const std::string& text) {
    std::lock_guard<std::mutex> lock(g_mu);
    if (!g_active || !g_active->live() || g_active->impl_->stop) return false;
    g_active->impl_->draw(text);
    return true;
}

}  // namespace fsf
