
#ifndef ATEAMS_ARITHMETIC_KERNEL_T
#define ATEAMS_ARITHMETIC_KERNEL_T

#ifndef ATEAMS_ARITHMETIC_KERNEL_H
#error __FILE__ should only be included from arithmetic/kernel.h.
#endif

#include "ATEAMS++/util.h"
#include "ATEAMS++/common.h"
#include "ATEAMS++/arithmetic/kernel.h"

#include <SparseRREF/sparse_mat.h>
#include <SparseRREF/sparse_vec.h>

using namespace std;

namespace ATEAMS::arithmetic {
	template <typename RingLike>
	inline SparseVector<RingLike> RandomLinearCombination(
		SparseMatrix<RingLike>& K,
		Ring* R,
		std::uniform_int_distribution<int>& intuniform,
		std::mt19937& RNG,
		ComputeResources<RingLike>& resources
	) {
		// Pre-size a vector of random coefficients to the size of the kernel.
		SparseVector<RingLike> rcoeffs;
		rcoeffs.reserve(K.ncol, false);
		rcoeffs.resize(K.ncol);

		// For each element of the kernel, sample a uniform random element of
		// the coefficient ring.
		for (int i=0; i < K.ncol; i++) {
			rcoeffs(i) = i;
			rcoeffs[i] = intuniform(RNG);
		}

		// Perform the multiplication.
		return SparseRightMultiplication<RingLike>(K, rcoeffs, R, resources);
	}


	template <typename RingLike>
	inline SparseVector<RingLike> RandomLinearCombination(
		SparseMatrix<RingLike>& K,
		Ring* R,
		std::uniform_int_distribution<int>& intuniform,
		std::vector<std::mt19937>& RNGs,
		ComputeResources<RingLike>& resources
	) {
		// Pre-size a vector of random coefficients to the size of the kernel.
		SparseVector<RingLike> rcoeffs;
		rcoeffs.reserve(K.ncol, false);
		rcoeffs.resize(K.ncol);

		// For each element of the kernel, sample a uniform random element of
		// the coefficient ring.
		#pragma omp parallel for default(shared) if(resources.parallel->enabled && K.ncol > resources.parallel->threshold)
		for (int i=0; i < K.ncol; i++) {
			rcoeffs(i) = i;
			rcoeffs[i] = intuniform(RNGs[omp_get_thread_num()]);
		}

		// Perform the multiplication.
		return SparseRightMultiplication<RingLike>(K, rcoeffs, R, resources);
	}


	template <typename RingLike>
	inline SparseVector<RingLike> SubmatrixKernelSample(
		SparseMatrix<RingLike>& A,
		Ring* R,
		vector<int>& include,
		std::uniform_int_distribution<int>& intuniform,
		std::mt19937& RNG,
		ComputeResources<RingLike>& resources,
		bool DEBUG
	) {
		// Instantiate a new matrix, copy in the rows to be included.
		SparseMatrix<RingLike> S(include.size(), A.ncol), kernel;

		#pragma omp parallel for default(shared) if (resources.parallel->enabled && include.size() > resources.parallel->threshold)
		for (int r=0; r < include.size(); r++) S[r] = A[include[r]];

		if (DEBUG) {
			// RREF (i.e. find the pivots for) the subcoboundary matrix.
			cerr << std::format("RREFing {}x{} coboundary matrix", S.nrow, S.ncol) << endl;
			SparsePivots pivots = SparseMatrixRREF<RingLike>(S, R, resources);

			// Find a kernel for the subcoboundary matrix.
			cerr << std::format("computing kernel of {}x{} coboundary matrix", S.nrow, S.ncol) << endl;
			kernel = SparseMatrixRREFKernel<RingLike>(S, R, pivots, resources);
		} else {
			kernel = SparseMatrixKernel<RingLike>(S, R, resources);
		}

		// Return a random linear combination of the columns.
		return RandomLinearCombination<RingLike>(kernel, R, intuniform, RNG, resources);
	}


	template <typename RingLike>
	inline SparseVector<RingLike> SubmatrixKernelSample(
		SparseMatrix<RingLike>& A,
		Ring* R,
		vector<int>& include,
		std::uniform_int_distribution<int>& intuniform,
		std::vector<std::mt19937>& RNGs,
		ComputeResources<RingLike>& resources,
		bool DEBUG
	) {
		// Instantiate a new matrix, copy in the rows to be included.
		SparseMatrix<RingLike> S(include.size(), A.ncol), kernel;

		#pragma omp parallel for default(shared) if (resources.parallel->enabled && include.size() > resources.parallel->threshold)
		for (int r=0; r < include.size(); r++) S[r] = A[include[r]];

		if (DEBUG) {
			// RREF (i.e. find the pivots for) the subcoboundary matrix.
			cerr << std::format("RREFing {}x{} coboundary matrix", S.nrow, S.ncol) << endl;
			SparsePivots pivots = SparseMatrixRREF<RingLike>(S, R, resources);

			// Find a kernel for the subcoboundary matrix.
			cerr << std::format("computing kernel of {}x{} coboundary matrix", S.nrow, S.ncol) << endl;
			kernel = SparseMatrixRREFKernel<RingLike>(S, R, pivots, resources);
		} else {
			kernel = SparseMatrixKernel<RingLike>(S, R, resources);
		}

		// Return a random linear combination of the columns.
		return RandomLinearCombination<RingLike>(kernel, R, intuniform, RNGs, resources);
	}


	template <typename RingLike>
	inline void NonzeroIndices(
		SparseMatrix<RingLike>& A,
		SparseVector<RingLike>& x,
		std::vector<int>& nonzero,
		Ring* R
	) {
		SparseVector<RingLike> coefficients = arithmetic::SparseRightMultiplication<RingLike>(
			A, x, R
		);

		// The cells we *ex*clude are the ones with (nonzero!) entries in
		// the coefficients vector.
		nonzero.resize(coefficients.size());
		for (int i=0; i < coefficients.size(); i++) nonzero[i] = coefficients(i);
	}


	template <typename RingLike>
	inline void NonzeroIndices(
		SparseMatrix<RingLike>& A,
		SparseVector<RingLike>& x,
		std::vector<int>& nonzero,
		Ring* R,
		ComputeResources<RingLike>& resources
	) {
		SparseVector<RingLike> coefficients = arithmetic::SparseRightMultiplication<RingLike>(
			A, x, R, resources
		);

		// The cells we *ex*clude are the ones with (nonzero!) entries in
		// the coefficients vector.
		nonzero.resize(coefficients.size());

		#pragma omp parallel for default(shared) if(resources.parallel->enabled)
		for (int i=0; i < coefficients.size(); i++) nonzero[i] = coefficients(i);
	}
}

#endif
