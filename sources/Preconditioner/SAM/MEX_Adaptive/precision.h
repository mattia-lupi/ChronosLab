/**
 * @file precision.h
 * @brief Precision and integer type definitions for SAM.
 */

#pragma once

#ifdef __cplusplus
#include <climits>
#include <cstdint>
#include <cstddef>
#else
#include <limits.h>
#include <stdint.h>
#include <stddef.h>
#endif

// Regular indices (rows/cols up to 2^31-1) and 64-bit offsets/nnz
#define IREG_LONG 0
#define IEXT_LONG 1

#if IREG_LONG
   typedef int64_t iReg;
#else
   typedef int iReg;
#endif

#if IEXT_LONG
   typedef int64_t iExt;
#else
   typedef int iExt;
#endif

#if defined(MATLAB_MEX_FILE) || defined(mllapack_h) || defined(refblas_h)
   typedef ptrdiff_t lapack_int;
#else
   #if !defined(LAPACK_INT) && !defined(LAPACK_H) && !defined(LAPACKE_H)
      typedef int lapack_int;
   #endif
#endif

typedef float rReg;
typedef double rExt;
