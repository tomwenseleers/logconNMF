// A read-only view of ZA and HP. The calling R frame keeps all owners alive.
// Rebuild at most one requested rectangle. Profile and spectral updates use
// their own writable blocks and commit only H, P and the background weights.
#ifndef LOGCONNMF_CONDITIONAL_STREAM_H
#define LOGCONNMF_CONDITIONAL_STREAM_H

namespace stream_fit {

inline bool implicit(const Environment &x) {
    return x.exists("implicit");
}

struct Contribution {
    const Span *span;
    const double *spectrum;
    size_t stride;
};

struct Signal {
    std::vector<Contribution> terms;

    void collect(const List &h, const NumericMatrix &p, int n, int m, SEXP columns = R_NilValue) {
        XPtr<Profiles> hp((SEXP)h["ptr"]);
        if (hp->n != n || hp->cols.size() != static_cast<size_t>(p.nrow()) || p.ncol() != m)
            stop("Profile and spectrum dimensions disagree in reconstruction.");
        const double *ptr = REAL(p);
        auto add = [&](int k) {
            const Span &s = hp->cols.at(k);
            if (!s.v.empty())
                terms.push_back({&s, ptr + k, static_cast<size_t>(p.nrow())});
        };
        if (Rf_isNull(columns)) {
            for (int k = 0; k < p.nrow(); ++k)
                add(k);
        } else {
            for (int id : as<IntegerVector>(columns))
                add(id - 1);
        }
    }

    void add(double *dest, int lo, int length, int first, int width, const int *cols) const {
        for (const auto &q : terms) {
            const auto &s = *q.span;
            const int a = std::max(lo, s.lo), b = std::min(lo + length, s.end());
            if (a >= b)
                continue;
            const double *v = s.v.data() + a - s.lo;
            for (int j = 0; j < width; ++j) {
                double *d = dest + static_cast<size_t>(j) * length + (a - lo);
                double w = q.spectrum[q.stride * (cols ? cols[j] - 1 : first + j)];
                if (w != 0.)
                    for (int i = 0; i < b - a; ++i)
                        d[i] += w * v[i];
            }
        }
    }
};

struct Source {
    int n, m, r;
    const double *z, *alpha;
    const int *row = nullptr, *ptr = nullptr;
    Signal local, fixed;

    explicit Source(Environment x, bool background_only = false) {
        List y = x["y"];
        IntegerVector dim = y["dim"];
        n = dim[0];
        m = dim[1];
        NumericMatrix a = x["alpha"];
        alpha = REAL(a);
        r = a.nrow();
        if (n < 1 || m < 1 || a.ncol() != m)
            stop("Invalid background coefficients.");
        SEXP basis = x["z"];
        if (Rf_inherits(basis, "dgCMatrix")) {
            S4 b(basis);
            IntegerVector sz = b.slot("Dim");
            if (sz[0] != n || sz[1] != r)
                stop("Invalid sparse background dimensions.");
            row = INTEGER((SEXP)b.slot("i"));
            ptr = INTEGER((SEXP)b.slot("p"));
            z = REAL((SEXP)b.slot("x"));
        } else {
            if (!Rf_isMatrix(basis) || TYPEOF(basis) != REALSXP || Rf_nrows(basis) != n ||
                Rf_ncols(basis) != r)
                stop("Invalid dense background dimensions.");
            z = REAL(basis);
        }
        // During a local rank search, the remaining components are part
        // of a fixed offset. Do not lose their signal on a rejected move.
        if (x.exists("fixed") && !Rf_isNull(x["fixed"])) {
            List f = x["fixed"];
            fixed.collect(as<List>(f["h"]), as<NumericMatrix>(f["p"]), n, m, f["cols"]);
        }
        if (!background_only) {
            Environment state = x["implicit"];
            local.collect(as<List>(x["h"]), as<NumericMatrix>(state["p"]), n, m);
        }
    }

    // Column-major slabs, as in the cached solver. Sum the signal and
    // background separately to keep the arithmetic close to sparse %*%.
    void render(double *bg, double *mu, int lo, int length, int first, int width,
                const int *columns = nullptr) const {
        if (!length || !width)
            return;
        const size_t size = static_cast<size_t>(length) * width;
        Vec scratch;
        if (!bg) {
            scratch.resize(length);
            bg = scratch.data();
        }
        if (mu) {
            std::fill_n(mu, size, 0.);
            local.add(mu, lo, length, first, width, columns);
        }
        for (int j = 0; j < width; ++j) {
            const int ion = columns ? columns[j] - 1 : first + j;
            double *b = bg + (scratch.empty() ? static_cast<size_t>(j) * length : 0);
            std::fill_n(b, length, 0.);
            for (int k = 0; k < r; ++k) {
                double w = alpha[k + static_cast<size_t>(ion) * r];
                if (w == 0.)
                    continue;
                if (ptr) {
                    int t = ptr[k], end = ptr[k + 1];
                    if (t == end || row[t] >= lo + length || row[end - 1] < lo)
                        continue;
                    if (row[t] < lo)
                        t = std::lower_bound(row + t, row + end, lo) - row;
                    for (; t < end && row[t] < lo + length; ++t)
                        b[row[t] - lo] += z[t] * w;
                } else {
                    const double *v = z + static_cast<size_t>(n) * k + lo;
                    for (int i = 0; i < length; ++i)
                        b[i] += w * v[i];
                }
            }
            for (int i = 0; i < length; ++i)
                b[i] = std::max(1e-8, b[i] + 1e-8);
            if (!fixed.terms.empty())
                fixed.add(b, lo, length, ion, 1, nullptr);
            if (mu) {
                double *v = mu + static_cast<size_t>(j) * length;
                for (int i = 0; i < length; ++i)
                    v[i] += b[i];
            }
        }
    }
};

// The support search visits a small neighbourhood of each profile.
// Each sample has at most one time tile and a worker owns the sample.
struct Local {
    Source source;
    int first = -1, length = 0;
    Vec mu, bg;
    explicit Local(Environment x) : source(x) {}
    void invalidate() { first = -1; }
    double get(int i, int j, bool background = false) {
        if (first < 0 || i < first || i >= first + length) {
            first = (i / 64) * 64;
            length = std::min(64, source.n - first);
            size_t count = static_cast<size_t>(length) * source.m;
            mu.resize(count);
            bg.resize(count);
            source.render(bg.data(), mu.data(), first, length, 0, source.m);
        }
        return (background ? bg : mu)[i - first + static_cast<size_t>(length) * j];
    }
};

} // namespace stream_fit
#endif
