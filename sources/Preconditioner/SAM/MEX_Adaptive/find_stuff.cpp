#include "find_stuff.h"
#include <algorithm>
#include <cmath>

double fullA0k(const std::size_t * RESTRICT iat0,
               const std::size_t * RESTRICT ja0, const double * RESTRICT coef0,
               const iReg k, double * RESTRICT A0k,
               iReg * RESTRICT A0k_idx, iReg &A0k_nnz) {

    for (iReg n = 0; n < A0k_nnz; ++n) {
        A0k[A0k_idx[n]] = 0.0;
        A0k_idx[n] = 0;
    }

    const std::size_t col_start = iat0[k];
    const std::size_t col_end   = iat0[k + 1];

    iReg local_nnz = 0;
    double sq_sum  = 0.0;

    for (std::size_t idx = col_start; idx < col_end; ++idx) {
        const iReg row = static_cast<iReg>(ja0[idx]);
        const double val = coef0[idx];
        A0k[row] = val;
        A0k_idx[local_nnz++] = row;
        sq_sum += val * val;
    }

    A0k_nnz = local_nnz;
    return std::sqrt(sq_sum);
}

void findNonZeroInColJ(const iReg *RESTRICT J, const std::size_t *RESTRICT iatk,
                       const std::size_t *RESTRICT jak, const iReg n2old, const iReg n2,
                       iReg *RESTRICT I, iReg &sizeI,
                       iReg *RESTRICT visited, const iReg tag) {

    for (iReg i = n2old; i < n2; ++i) {
        const iReg row = J[i];
        const std::size_t start = iatk[row];
        const std::size_t end   = iatk[row + 1];

        for (std::size_t j = start; j < end; ++j) {
            const iReg val = static_cast<iReg>(jak[j]);
            if (visited[val] != tag) {
                visited[val] = tag;
                I[sizeI++] = val;
            }
        }
    }
}

void getA0k(double *a0k, const iReg *I, iReg sizeI, iReg oldSizeI, const double* fullA0k) {
    for (iReg i = oldSizeI; i < sizeI; ++i) {
        a0k[i] = fullA0k[I[i]];
    }
}

void getAhat_direct(const iReg * RESTRICT posInI, iReg sizeI,
                    const iReg * RESTRICT J, iReg Jstart, iReg Jend,
                    const std::size_t * RESTRICT iatkT, const std::size_t * RESTRICT jakT,
                    const double * RESTRICT coefkT, double * RESTRICT Ahat,
                    std::size_t &Astart) {

    const iReg nJ = Jend - Jstart;
    const std::size_t base_Astart = Astart;
    const std::size_t block_elems = static_cast<std::size_t>(sizeI) * static_cast<std::size_t>(nJ);
    std::fill_n(Ahat + base_Astart, block_elems, 0.0);

    for (iReg j = Jstart; j < Jend; ++j) {
        const iReg colJ = J[j];
        const std::size_t col_start = iatkT[colJ];
        const std::size_t col_end   = iatkT[colJ + 1];
        double * RESTRICT dst = Ahat + base_Astart + static_cast<std::size_t>(j - Jstart) * static_cast<std::size_t>(sizeI);
        for (std::size_t p = col_start; p < col_end; ++p) {
            dst[posInI[jakT[p]]] = coefkT[p];
        }
    }

    Astart += block_elems;
}

void getAJ(const iReg *J, iReg Jstart, iReg Jend, const std::size_t *jatk,
           const std::size_t *iak, const double *coefk,
           const std::size_t **iaAJ, const double **coefAJ, std::size_t *jatAJ) {

    std::size_t current_nnz = jatAJ[Jstart];

    for (iReg i = Jstart; i < Jend; ++i) {
        const iReg col_A = J[i];
        const std::size_t start_A = jatk[col_A];
        const std::size_t end_A   = jatk[col_A + 1];
        const std::size_t num_elements = end_A - start_A;

        iaAJ[i]   = &iak[start_A];
        coefAJ[i] = &coefk[start_A];

        current_nnz += num_elements;
        jatAJ[i + 1] = current_nnz;
    }
}

void findJtilde(iReg *Jtilde, iReg &JtildeSize,
                const iReg* RESTRICT L, const iReg sizeL,
                const std::size_t* RESTRICT iatk, const std::size_t* RESTRICT jak,
                const iReg* RESTRICT J, const iReg sizeJ,
                uint8_t* RESTRICT seen) {
    JtildeSize = 0;
    if (sizeL == 0) {
        return;
    }

    for (iReg i = 0; i < sizeJ; ++i) {
        seen[J[i]] = 1;
    }

    for (iReg i = 0; i < sizeL; ++i) {
        const iReg l_idx = L[i];
        const std::size_t start = iatk[l_idx];
        const std::size_t end   = iatk[l_idx + 1];

        std::size_t j = start;
        for (; j + 7 < end; j += 8) {
            const iReg val0 = static_cast<iReg>(jak[j]);
            const iReg val1 = static_cast<iReg>(jak[j + 1]);
            const iReg val2 = static_cast<iReg>(jak[j + 2]);
            const iReg val3 = static_cast<iReg>(jak[j + 3]);
            const iReg val4 = static_cast<iReg>(jak[j + 4]);
            const iReg val5 = static_cast<iReg>(jak[j + 5]);
            const iReg val6 = static_cast<iReg>(jak[j + 6]);
            const iReg val7 = static_cast<iReg>(jak[j + 7]);

            if (!seen[val0]) { seen[val0] = 1; Jtilde[JtildeSize++] = val0; }
            if (!seen[val1]) { seen[val1] = 1; Jtilde[JtildeSize++] = val1; }
            if (!seen[val2]) { seen[val2] = 1; Jtilde[JtildeSize++] = val2; }
            if (!seen[val3]) { seen[val3] = 1; Jtilde[JtildeSize++] = val3; }
            if (!seen[val4]) { seen[val4] = 1; Jtilde[JtildeSize++] = val4; }
            if (!seen[val5]) { seen[val5] = 1; Jtilde[JtildeSize++] = val5; }
            if (!seen[val6]) { seen[val6] = 1; Jtilde[JtildeSize++] = val6; }
            if (!seen[val7]) { seen[val7] = 1; Jtilde[JtildeSize++] = val7; }
        }
        for (; j < end; ++j) {
            const iReg val = static_cast<iReg>(jak[j]);
            if (!seen[val]) {
                seen[val] = 1;
                Jtilde[JtildeSize++] = val;
            }
        }
    }

    for (iReg i = 0; i < sizeJ; ++i) {
        seen[J[i]] = 0;
    }
    for (iReg i = 0; i < JtildeSize; ++i) {
        seen[Jtilde[i]] = 0;
    }
}
