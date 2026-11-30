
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
	inline SparseVector<RingLike> SubmatrixKernelSample(
		SparseMatrix<RingLike> coboundary,
		Ring* R,
		vector<int> exclude,
		std::uniform_int_distribution<int>& intuniform,
		std::mt19937& RNG,
		ComputeResources<RingLike>& resources,
		bool DEBUG
	) {
		// Shrink the coboundary matrix to the appropriate size.
		for (auto i : exclude) coboundary[i].zero();
		coboundary.clear_zero_row(); // TODO check the performance of this!
		coboundary.compress();

		SparseMatrix<RingLike> kernel;

		if (DEBUG) {
			// RREF (i.e. find the pivots for) the subcoboundary matrix.
			cerr << std::format("RREFing {}x{} coboundary matrix", coboundary.nrow, coboundary.ncol) << endl;
			SparsePivots pivots = SparseMatrixRREF<RingLike>(coboundary, R, resources);

			// Find a kernel for the subcoboundary matrix.
			cerr << std::format("computing kernel of {}x{} coboundary matrix", coboundary.nrow, coboundary.ncol) << endl;
			kernel = SparseMatrixRREFKernel<RingLike>(coboundary, R, pivots, resources);
		} else {
			kernel = SparseMatrixKernel<RingLike>(coboundary, R, resources);
		}

		// Return a random linear combination of the columns.
		return RandomLinearCombination<RingLike>(kernel, R, intuniform, RNG, resources);
	}

	template <typename RingLike>
	inline std::vector<int> NonzeroIndices(
		SparseMatrix<RingLike>& A,
		SparseVector<RingLike>& x,
		Ring* R
	) {
		std::vector<int> exclude;

		SparseVector<RingLike> coefficients = arithmetic::SparseRightMultiplication<RingLike>(
			A, x, R
		);

		// The cells we *ex*clude are the ones with (nonzero!) entries in
		// the coefficients vector.
		for (int i=0; i < coefficients.size(); i++) exclude.push_back((int)coefficients(i));

		return exclude;
	}


	template <typename RingLike>
	inline std::vector<int> NonzeroIndices(
		SparseMatrix<RingLike>& A,
		SparseVector<RingLike>& x,
		Ring* R,
		ComputeResources<RingLike>& resources
	) {

		SparseVector<RingLike> coefficients = arithmetic::SparseRightMultiplication<RingLike>(
			A, x, R, resources
		);

		// The cells we *ex*clude are the ones with (nonzero!) entries in
		// the coefficients vector.
		std::vector<int> exclude(coefficients.size());
		for (int i=0; i < coefficients.size(); i++) exclude[i] = coefficients(i);

		return exclude;
	}
}

#endif
