/*
 *  BART: Bayesian Additive Regression Trees
 *  Copyright (C) 2017 Robert McCulloch and Rodney Sparapani
 *
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, a copy is available at
 *  https://www.R-project.org/Licenses/GPL-2
 */

// No floating-point contraction (fused multiply-add) in this file, so the draws do
// not depend on whether the compiler fuses multiply-adds.  GCC does not fuse on
// x86-64 without -mfma; a build that does contract is detected at run time
// (gk61::contractionDetected()).
#if defined(__clang__)
#pragma clang fp contract(off)
#endif

#include "common.h"

#ifndef NoRcpp

RcppExport SEXP mc_cores_openmp(void) {

#else

int mc_cores_openmp(void) {

#endif

#ifdef _OPENMP

int mc_cores_openmp=omp_get_num_threads();

#else

int mc_cores_openmp=0;

#endif

#ifndef NoRcpp

return Rcpp::wrap(mc_cores_openmp);

#else

return mc_cores_openmp;

#endif

}

