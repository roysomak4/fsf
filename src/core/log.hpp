// Where fsf's messages go.
//
// stdout carries only the short step lines (Progress) and the final result line. Everything else
// goes to two files in the sample's output folder, opened by the top-level command (`fsf run`, or
// `fsf inspect` / `fsf prep-lib` run on their own):
//   fsf.log   details: notes, warnings, errors, and the output of every program fsf starts (STAR);
//   cmds.txt  every command run, in order, with its time and exit status, ready to paste.
// The owner exports FSF_LOG and FSF_CMDS, so the fsf processes it starts (FusionInspector's
// steps) write to the same files: their stdout and stderr already go to fsf.log, and the owner
// shows their warnings on the terminal after each command.
//
// With no log open (a stage subcommand run by hand), notes and warnings go to stderr.
#pragma once
#include <string>
#include <vector>

namespace fsf {

// Top-level command: opens <dir>/<log_name> (and <dir>/cmds.txt unless cmds is false) for
// appending, so a resumed run adds to them, and records `command_line`.
void log_open(const std::string& dir, const std::string& command_line, const char* log_name = "fsf.log", bool cmds = true);
// Called by main(): an fsf process started under an owner attaches to its files.
void log_init_from_env();
bool log_is_open();   // true in the owner after log_open() and in its fsf children
bool log_owner();     // true only in the process that called log_open()
const std::string& log_path();

// A detail line (fsf.log, or stderr without a log). A trailing newline is optional.
void note(const char* fmt, ...) __attribute__((format(printf, 1, 2)));
// "warning: ..." on the terminal (once per distinct text in a run) and in fsf.log.
void warn(const char* fmt, ...) __attribute__((format(printf, 1, 2)));

// Records a command in cmds.txt. `how` replaces the exit/time fields (e.g. "in-process").
void log_cmd(const std::string& cmd, int rc, double secs, const char* how = nullptr);
// Runs `cmd` with `shell` -c and returns its exit status. cmds.txt gets the command when it starts
// and its status and time when it ends (what it runs itself comes in between, indented). In the owner the
// child's stdout and stderr go to fsf.log, and its warnings are shown when it ends.
int run_logged(const char* shell, const std::string& cmd);
// Owner: shows warnings that fsf children wrote to fsf.log since the last call.
void log_show_child_warnings();
// The last `n` lines of fsf.log (for an error message).
std::string log_tail(int n);
// "error: <step> failed (exit N)", the log's last lines and where the log is; then exits 1.
[[noreturn]] void die_child(const std::string& what, int rc);

// "4.1s", "6m 02s", "1h 03m".
std::string format_duration(double secs);
// 11166553 -> "11,166,553".
std::string with_commas(long long n);
// Joins argv into one line, quoting words a shell would split.
std::string shell_join(const std::vector<std::string>& args);
std::string shell_quote(const std::string& s);

}  // namespace fsf
