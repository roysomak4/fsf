// Step lines on stdout (fsf run, fsf inspect, fsf prep-lib).
//
// On a terminal (stdout is a tty, TERM isn't "dumb") every step has a line that shows a spinner
// and its elapsed time while it runs, then a check (or a cross), its time and a short note.
// Warnings print above that block (progress_print_above). NO_COLOR turns colour off; a locale
// that isn't UTF-8 gets ASCII symbols. Anywhere else (a pipe, `docker run` without -t) each step
// prints one line when it ends: "  STAR alignment      6m 02s   note".
#pragma once
#include <cstddef>
#include <string>
#include <vector>

namespace fsf {

// Prints `text` above the live step lines; false (nothing printed) when there are none.
bool progress_print_above(const std::string& text);

class Progress {
public:
    explicit Progress(std::vector<std::string> names);
    ~Progress();   // draws the final state and stops
    Progress(const Progress&) = delete;
    Progress& operator=(const Progress&) = delete;

    void start(size_t step);
    // `note` is shown after the time (a result, or for a failure what went wrong).
    void done(size_t step, bool ok = true, const std::string& note = "");
    // The step didn't need to run (its checkpoint exists).
    void skip(size_t step, const std::string& note = "done earlier");
    bool live() const { return live_; }

private:
    friend bool progress_print_above(const std::string& text);
    struct Impl;
    Impl* impl_;
    bool live_;
};

}  // namespace fsf
