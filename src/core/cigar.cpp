#include "core/cigar.hpp"

namespace fsf {

CigarStatus parse_chimeric_cigar(int64_t aln_start, sv c, std::vector<AlignedBlock>& out, char* bad_op) {
    out.clear();
    int64_t g = aln_start - 1;  // just before the first aligned base
    int64_t q = 0;
    size_t i = 0;
    const size_t n = c.size();
    while (i < n) {
        if (!is_digit(c[i])) { i++; continue; }
        // A maximal digit run must be followed by [A-Zp] to form a token. If it isn't, the
        // regex can't match starting anywhere inside the run either, so skip the whole run.
        int64_t len = 0;
        while (i < n && is_digit(c[i])) { len = len * 10 + (c[i] - '0'); i++; }
        if (i == n) break;
        char op = c[i];
        if (!((op >= 'A' && op <= 'Z') || op == 'p')) continue;
        i++;
        switch (op) {
            case 'M':
                out.push_back({g + 1, g + len, q + 1, q + len});
                g += len;
                q += len;
                break;
            case 'D': case 'N': case 'p': g += len; break;
            case 'I': case 'S': case 'H': q += len; break;
            default:
                if (bad_op) *bad_op = op;
                return CigarStatus::BadOp;
        }
    }
    return CigarStatus::Ok;
}

}  // namespace fsf
