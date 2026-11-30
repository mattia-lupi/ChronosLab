#pragma once
#include "precision.h"
#include <cstddef>
#include <vector>

struct SamAdaptiveCscOutput {
    std::vector<std::size_t> jcN;
    std::vector<iReg> colSize;
    std::vector<iReg> storageJ;
    std::vector<double> storageN;
    iReg maxJsize = 0;
    double avg_resRelNorm = 0.0;
};

void cpt_sam_adaptive_csc(const std::size_t *iatk, const std::size_t *jak, const double *coefkT,
                          const std::size_t *iat0, const std::size_t *ja0, const double *coef0,
                          iReg nthread, iReg n_step, iReg step_size, double eps, iReg nn_A,
                          bool isLeft, SamAdaptiveCscOutput &out);

void scatter_sam_adaptive_csc(iReg nn_A, iReg nthread, bool isLeft, const SamAdaptiveCscOutput &out,
                              std::size_t *out_jc, std::size_t *out_ir, double *out_pr);
