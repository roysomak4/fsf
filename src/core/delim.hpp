// Tab-delimited tables with a header line, read and written as PerlLib/DelimParser.pm does.
#pragma once
#include <string>
#include <vector>

#include "core/out_buf.hpp"

namespace fsf {

using Row = std::vector<std::string>;

struct Table {
    std::vector<std::string> cols;
    std::vector<Row> rows;
    // Index of a column, or -1.
    int col(const std::string& name) const;
    // Index of a column; dies with DelimParser's message if it is missing.
    int need(const std::string& name, const std::string& what) const;
};

// DelimParser::Reader: the header is the first line, chomped and split on tabs; each row is split
// with its newline still on and then the last field chomped, and must have exactly as many fields
// as the header (dies otherwise).
Table read_table(const std::string& path);

// What writing a table and reading it back does to it: tabs and newlines inside fields become
// spaces. Applied when tables are handed between stages in memory.
void clean_table(Table& t);

// DelimParser::Writer: the header line, then rows; tabs and newlines inside a field become spaces.
// Writes to `path`, to stdout if path is "-", or nowhere if path is "" (an intermediate file the
// caller doesn't want).
class TableWriter {
public:
    TableWriter(const std::string& path, const std::vector<std::string>& cols);
    ~TableWriter();
    TableWriter(const TableWriter&) = delete;
    TableWriter& operator=(const TableWriter&) = delete;
    void row(const Row& r);

private:
    int fd_;
    bool own_fd_, enabled_;
    OutBuf out_;
    std::string path_;
};

}  // namespace fsf
