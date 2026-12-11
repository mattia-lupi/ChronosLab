#include "cpt_resRho.h"
#include "precision.h"
#include <vector>
#include <algorithm>
#include <cmath>

void cptRhoJ2_direct(const iReg JtildeSize,
                     double * RESTRICT scores,
                     const std::size_t* RESTRICT iatkT,
                     const std::size_t* RESTRICT jakT,
                     const double* RESTRICT coefkT,
                     const double * RESTRICT res,
                     const double * RESTRICT colANorm,
                     const iReg * RESTRICT Jtilde) {

    for (iReg i = 0; i < JtildeSize; ++i) {
        if (i + 2 < JtildeSize) {
            const iReg next_col = Jtilde[i + 2];
            const std::size_t next_start = iatkT[next_col];
#if defined(__GNUC__) || defined(__clang__)
            __builtin_prefetch(&jakT[next_start], 0, 1);
            __builtin_prefetch(&coefkT[next_start], 0, 1);
#endif
        }

        const iReg col_A = Jtilde[i];
        const double col_norm_sq = colANorm[col_A];
        if (col_norm_sq <= 0.0) {
            scores[i] = -1.0;
            continue;
        }

        const std::size_t start_A = iatkT[col_A];
        const std::size_t end_A   = iatkT[col_A + 1];
        const std::size_t num_elements = end_A - start_A;

        const std::size_t* RESTRICT ptr_ia = &jakT[start_A];
        const double* RESTRICT ptr_coef = &coefkT[start_A];

        double sum0 = 0.0, sum1 = 0.0, sum2 = 0.0, sum3 = 0.0;
        double sum4 = 0.0, sum5 = 0.0, sum6 = 0.0, sum7 = 0.0;

        const std::size_t* end_block = ptr_ia + (num_elements & ~static_cast<std::size_t>(7));

        while (ptr_ia < end_block) {
            sum0 += ptr_coef[0] * res[ptr_ia[0]];
            sum1 += ptr_coef[1] * res[ptr_ia[1]];
            sum2 += ptr_coef[2] * res[ptr_ia[2]];
            sum3 += ptr_coef[3] * res[ptr_ia[3]];
            sum4 += ptr_coef[4] * res[ptr_ia[4]];
            sum5 += ptr_coef[5] * res[ptr_ia[5]];
            sum6 += ptr_coef[6] * res[ptr_ia[6]];
            sum7 += ptr_coef[7] * res[ptr_ia[7]];

            ptr_ia += 8;
            ptr_coef += 8;
        }

        double sum = ((sum0 + sum1) + (sum2 + sum3)) +
                     ((sum4 + sum5) + (sum6 + sum7));

        const std::size_t* end_ia = &jakT[start_A] + num_elements;
        while (ptr_ia < end_ia) {
            sum += ptr_coef[0] * res[ptr_ia[0]];
            ptr_ia++;
            ptr_coef++;
        }

        // Maximize (r^T A_{:,j})^2 / ||A_{:,j}||^2 directly to avoid cancellation
        scores[i] = (sum * sum) / col_norm_sq;
    }
}

iReg cptRhoJ2_direct_min(const iReg JtildeSize,
                         const std::size_t* RESTRICT iatkT,
                         const std::size_t* RESTRICT jakT,
                         const double* RESTRICT coefkT,
                         const double * RESTRICT res,
                         const double * RESTRICT colANorm,
                         const iReg * RESTRICT Jtilde) {
    if (JtildeSize <= 0) return 0;

    double best_score = -2.0;
    iReg best_col = 0;
    iReg best_idx = 0;

    for (iReg i = 0; i < JtildeSize; ++i) {
        if (i + 2 < JtildeSize) {
            const iReg next_col = Jtilde[i + 2];
            const std::size_t next_start = iatkT[next_col];
#if defined(__GNUC__) || defined(__clang__)
            __builtin_prefetch(&jakT[next_start], 0, 1);
            __builtin_prefetch(&coefkT[next_start], 0, 1);
#endif
        }

        const iReg col_A = Jtilde[i];
        const double col_norm_sq = colANorm[col_A];
        double score;
        if (col_norm_sq <= 0.0) {
            score = -1.0;
        } else {
            const std::size_t start_A = iatkT[col_A];
            const std::size_t end_A   = iatkT[col_A + 1];
            const std::size_t num_elements = end_A - start_A;

            const std::size_t* RESTRICT ptr_ia = &jakT[start_A];
            const double* RESTRICT ptr_coef = &coefkT[start_A];

            double sum0 = 0.0, sum1 = 0.0, sum2 = 0.0, sum3 = 0.0;
            double sum4 = 0.0, sum5 = 0.0, sum6 = 0.0, sum7 = 0.0;

            const std::size_t* end_block = ptr_ia + (num_elements & ~static_cast<std::size_t>(7));

            while (ptr_ia < end_block) {
                sum0 += ptr_coef[0] * res[ptr_ia[0]];
                sum1 += ptr_coef[1] * res[ptr_ia[1]];
                sum2 += ptr_coef[2] * res[ptr_ia[2]];
                sum3 += ptr_coef[3] * res[ptr_ia[3]];
                sum4 += ptr_coef[4] * res[ptr_ia[4]];
                sum5 += ptr_coef[5] * res[ptr_ia[5]];
                sum6 += ptr_coef[6] * res[ptr_ia[6]];
                sum7 += ptr_coef[7] * res[ptr_ia[7]];

                ptr_ia += 8;
                ptr_coef += 8;
            }

            double sum = ((sum0 + sum1) + (sum2 + sum3)) +
                         ((sum4 + sum5) + (sum6 + sum7));

            const std::size_t* end_ia = &jakT[start_A] + num_elements;
            while (ptr_ia < end_ia) {
                sum += ptr_coef[0] * res[ptr_ia[0]];
                ptr_ia++;
                ptr_coef++;
            }

            score = (sum * sum) / col_norm_sq;
        }

        if (i == 0 || score > best_score || (score == best_score && col_A < best_col)) {
            best_score = score;
            best_col = col_A;
            best_idx = i;
        }
    }
    return best_idx;
}

void cptRes(iReg nn_A, iReg sizeJ, const std::size_t * RESTRICT jatAJ,
            const std::size_t * const * RESTRICT iaAJ,
            const double * const * RESTRICT coefAJ,
            const double * RESTRICT mHat,
            const iReg * RESTRICT A0k_idx, const double * RESTRICT A0k, iReg A0k_nnz,
            double normA0k,
            double * RESTRICT res, iReg * RESTRICT L, iReg &usedL,
            double &resRelNorm, double &resNorm,
            iReg * RESTRICT ws_idx,
            uint32_t * RESTRICT ws_mark, uint32_t &ws_tag) {

    for (iReg n = 0; n < usedL; ++n) {
        res[L[n]] = 0.0;
    }

    // Per-call stamp prevents duplicate pushes into ws_idx on exact cancellation
    ++ws_tag;
    if (ws_tag == 0) {
        std::fill(ws_mark, ws_mark + nn_A, 0);
        ws_tag = 1;
    }

    iReg ws_count = 0;

    for (iReg j = 0; j < sizeJ; ++j) {
        const double m_j = mHat[j];
        if (m_j == 0.0) continue;

        const std::size_t* RESTRICT col_ia = iaAJ[j];
        const double* RESTRICT col_coef = coefAJ[j];
        const std::size_t num_elements = jatAJ[j + 1] - jatAJ[j];

        for (std::size_t k = 0; k < num_elements; ++k) {
            const iReg row = static_cast<iReg>(col_ia[k]);
            if (ws_mark[row] != ws_tag) {
                ws_mark[row] = ws_tag;
                ws_idx[ws_count++] = row;
            }
            res[row] += col_coef[k] * m_j;
        }
    }

    double normAjMh_sq = 0.0;
    for (iReg n = 0; n < ws_count; ++n) {
        const double spmv_val = res[ws_idx[n]];
        normAjMh_sq += spmv_val * spmv_val;
    }

    for (iReg n = 0; n < A0k_nnz; ++n) {
        const iReg row = A0k_idx[n];
        if (ws_mark[row] != ws_tag) {
            ws_mark[row] = ws_tag;
            ws_idx[ws_count++] = row;
        }
        res[row] -= A0k[row];
    }

    double sq_sum = 0.0;
    iReg local_usedL = 0;

    for (iReg n = 0; n < ws_count; ++n) {
        const iReg row = ws_idx[n];
        const double final_res = res[row];

        if (final_res != 0.0) {
            L[local_usedL++] = row;
            sq_sum += final_res * final_res;
        }
    }

    usedL = local_usedL;

    const double normAjMh = std::sqrt(normAjMh_sq);
    resNorm = std::sqrt(sq_sum);
    const double denom = normAjMh + normA0k;
    resRelNorm = (denom > 0.0) ? (2.0 * resNorm / denom) : 0.0;
}

inline void replace_heap_top(Candidate* heap, iReg k, const Candidate& new_cand) {
    iReg i = 0;
    while (true) {
        const iReg left = 2 * i + 1;
        if (left >= k) break;
        const iReg right = left + 1;
        iReg worst_child = left;

        if (right < k && isBetterCandidate(heap[left], heap[right])) {
            worst_child = right;
        }
        if (!isBetterCandidate(new_cand, heap[worst_child])) break;

        heap[i] = heap[worst_child];
        i = worst_child;
    }
    heap[i] = new_cand;
}

iReg multiMinIdx(iReg step_size, iReg JtildeSize, const iReg *Jtilde, const double *scores, iReg *Jstart) {
    const iReg keep = std::min(step_size, JtildeSize);
    if (keep <= 0) return 0;

    constexpr size_t STACK_CAPACITY = 64;
    Candidate local_buffer[STACK_CAPACITY];
    Candidate* heap = local_buffer;
    std::vector<Candidate> fallback_vec;
    if (static_cast<size_t>(keep) > STACK_CAPACITY) {
        fallback_vec.resize(keep);
        heap = fallback_vec.data();
    }

    for (iReg i = 0; i < keep; ++i) {
        heap[i] = { scores[i], Jtilde[i] };
    }

    auto heap_cmp = [](const Candidate& a, const Candidate& b) {
        return isBetterCandidate(a, b);
    };
    std::make_heap(heap, heap + keep, heap_cmp);

    for (iReg i = keep; i < JtildeSize; ++i) {
        const Candidate cand{ scores[i], Jtilde[i] };
        if (isBetterCandidate(cand, heap[0])) {
            replace_heap_top(heap, keep, cand);
        }
    }

    std::sort(heap, heap + keep, [](const Candidate& a, const Candidate& b) {
        return a.j_val < b.j_val;
    });

    for (iReg i = 0; i < keep; ++i) {
        Jstart[i] = heap[i].j_val;
    }
    return keep;
}
