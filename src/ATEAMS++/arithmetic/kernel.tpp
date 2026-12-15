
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

#include <execution>

using namespace std;

namespace ATEAMS::arithmetic {

	template <typename RingLike>
	inline void RandomLinearCombination(
		SparseMatrix<RingLike>& K,
		SparseVector<RingLike>& r,
		Ring* R,
		std::uniform_int_distribution<int>& intuniform,
		std::vector<std::mt19937>& RNGs,
		ComputeResources<RingLike>& resources
	) {
		// Pre-size a vector of random coefficients to the size of the kernel.
		SparseVector<RingLike> rcoeffs;
		rcoeffs.reserve(K.ncol, false);
		rcoeffs.resize(K.ncol);

		#pragma omp parallel for firstprivate(intuniform) schedule(runtime) if(resources.parallel->parallel(K.ncol) && RNGs.size() > 1)
		for (int i=0; i < K.ncol; i++) {
			rcoeffs(i) = i;
			rcoeffs[i] = intuniform(RNGs[omp_get_thread_num()]);
		}

		#ifndef NDEBUG
			std::cerr << "created a vector of random coefficients. multiplying..." << std::endl;
		#endif

		// Perform the multiplication.
		SparseRightMultiplication<RingLike>(K, rcoeffs, r, R, resources);
	}


	template <typename RingLike>
	inline SparseVector<RingLike> RandomLinearCombination(
		SparseMatrix<RingLike>& K,
		Ring* R,
		std::uniform_int_distribution<int>& intuniform,
		std::mt19937& RNG,
		ComputeResources<RingLike>& resources
	) {
		SparseVector<RingLike> r;
		std::vector<std::mt19937> RNGs = {RNG};
		RandomLinearCombination<RingLike>(K, r, R, intuniform, RNGs, resources);
		return r;
	}


	template <typename RingLike>
	inline SparseVector<RingLike> RandomLinearCombination(
		SparseMatrix<RingLike>& K,
		Ring* R,
		std::uniform_int_distribution<int>& intuniform,
		std::vector<std::mt19937>& RNGs,
		ComputeResources<RingLike>& resources
	) {
		SparseVector<RingLike> r;
		RandomLinearCombination<RingLike>(K, r, R, intuniform, RNGs, resources);
		return r;
	}


	template <typename RingLike>
	inline void SubmatrixKernelSample(
		SparseMatrix<RingLike>& A,
		SparseVector<RingLike>& sample,
		Ring* R,
		vector<int>& include,
		std::uniform_int_distribution<int>& intuniform,
		std::vector<std::mt19937>& RNGs,
		ComputeResources<RingLike>& resources
	) {
		// Instantiate a new matrix, copy in the rows to be included.
		SparseMatrix<RingLike> S(include.size(), A.ncol), kernel;

		#pragma omp parallel for schedule(runtime) if(resources.parallel->parallel(include.size()))
		for (int r=0; r < include.size(); r++) S[r] = A[include[r]];

		#ifndef NDEBUG
			// RREF (i.e. find the pivots for) the subcoboundary matrix.
			cerr << std::format("RREFing {}x{} coboundary matrix", S.nrow, S.ncol) << endl;
			SparsePivots pivots = SparseMatrixRREF<RingLike>(S, R, resources);

			// Find a kernel for the subcoboundary matrix.
			cerr << std::format("computing kernel of {}x{} coboundary matrix", S.nrow, S.ncol) << endl;
			kernel = SparseMatrixRREFKernel<RingLike>(S, R, pivots, resources);
		#else
			kernel = SparseMatrixKernel<RingLike>(S, R, resources);
		#endif

		// Get a random linear combination of the columns.
		RandomLinearCombination<RingLike>(kernel, sample, R, intuniform, RNGs, resources);
	}


	template <typename RingLike>
	inline SparseVector<RingLike> SubmatrixKernelSample(
		SparseMatrix<RingLike>& A,
		Ring* R,
		vector<int>& include,
		std::uniform_int_distribution<int>& intuniform,
		std::mt19937& RNG,
		ComputeResources<RingLike>& resources
	) {
		SparseVector<RingLike> sample;
		std::vector<std::mt19937> RNGs = {RNG};
		SubmatrixKernelSample<RingLike>(A, sample, R, include, intuniform, RNGs, resources);
		return sample;
	}

	template <typename RingLike>
	inline void SubmatrixKernelSample(
		SparseMatrix<RingLike>& A,
		SparseVector<RingLike>& sample,
		Ring* R,
		vector<int>& include,
		std::uniform_int_distribution<int>& intuniform,
		std::mt19937& RNG,
		ComputeResources<RingLike>& resources
	) {
		std::vector<std::mt19937> RNGs = {RNG};
		SubmatrixKernelSample<RingLike>(A, sample, R, include, intuniform, RNGs, resources);
	}


	template <typename RingLike>
	inline SparseVector<RingLike> SubmatrixKernelSample(
		SparseMatrix<RingLike>& A,
		Ring* R,
		vector<int>& include,
		std::uniform_int_distribution<int>& intuniform,
		std::vector<std::mt19937>& RNGs,
		ComputeResources<RingLike>& resources
	) {
		SparseVector<RingLike> sample;
		SubmatrixKernelSample<RingLike>(A, sample, R, include, intuniform, RNGs, resources);
		return sample;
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
		
		#pragma omp parallel for schedule(static) if(resources.parallel->parallel(coefficients.size()))
		for (int i=0; i < coefficients.size(); i++) nonzero[i] = coefficients(i);
	}
}

#endif
