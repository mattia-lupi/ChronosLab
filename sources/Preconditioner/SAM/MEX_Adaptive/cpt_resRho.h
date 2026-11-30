#pragma once
#include "precision.h"

#if defined(_MSC_VER)
    #define RESTRICT __restrict
#elif defined(__GNUC__) || defined(__clang__)
    #define RESTRICT __restrict__
#else
    #define RESTRICT
#endif

void cptRhoJ2_direct(const iReg JtildeSize,
                     double * RESTRICT scores,
                     const std::size_t* RESTRICT iatkT,
                     const std::size_t* RESTRICT jakT,
                     const double* RESTRICT coefkT,
                     const double * RESTRICT res,
                     const double * RESTRICT colANorm,
                     const iReg * RESTRICT Jtilde);

iReg cptRhoJ2_direct_min(const iReg JtildeSize,
                         const std::size_t* RESTRICT iatkT,
                         const std::size_t* RESTRICT jakT,
                         const double* RESTRICT coefkT,
                         const double * RESTRICT res,
                         const double * RESTRICT colANorm,
                         const iReg * RESTRICT Jtilde);

void cptRes(iReg nn_A, iReg sizeJ, const std::size_t * RESTRICT jatAJ,
            const std::size_t * const * RESTRICT iaAJ,
            const double * const * RESTRICT coefAJ,
            const double * RESTRICT mHat,
            const iReg * RESTRICT A0k_idx, const double * RESTRICT A0k, iReg A0k_nnz,
            double normA0k,
            double * RESTRICT res, iReg * RESTRICT L, iReg &usedL,
            double &resRelNorm, double &resNorm,
            iReg * RESTRICT ws_idx,
            uint32_t * RESTRICT ws_mark, uint32_t &ws_tag);

struct Candidate {
    double score;
    iReg j_val;
};

inline bool isBetterCandidate(const Candidate& a, const Candidate& b) {
    return (a.score > b.score) || (a.score == b.score && a.j_val < b.j_val);
}

inline void replace_heap_top(Candidate* heap, iReg k, const Candidate& new_cand);
iReg multiMinIdx(iReg step_size, iReg JtildeSize, const iReg *Jtilde, const double *scores, iReg *Jstart);
