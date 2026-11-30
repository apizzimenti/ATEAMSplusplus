
#ifndef ATEAMS_ARITHMETIC_KERNEL_T
#define ATEAMS_ARITHMETIC_KERNEL_T

#ifndef ATEAMS_ARITHMETIC_KERNEL_H
#error __FILE__ should only be included from arithmetic/kernel.h.
#endif

#include "ATEAMS++/util.h"
#include "ATEAMS++/common.h"
#include "ATEAMS++/arithmetic/kernel.h"

#include <random>
#include <SparseRREF/sparse_mat.h>
#include <SparseRREF/sparse_vec.h>

using namespace std;

namespace ATEAMS::arithmetic {
	template <typename RingLike>
	inline SparseVector<RingLike> randomLinearCombination(
		SparseMatrix<RingLike>& K,
		SparseVector<RingLike>& z,
		Ring* R,
		std::uniform_int_distribution<int>& intuniform,
		std::mt19937& RNG,
		ComputeResources<RingLike>& resources
	) {
		// Create a vector of random coefficients, multiply the kernel on the right, done.
		// SparseVector<RingLike> rcoeffs;
		// rcoeffs.reserve(K.ncol, false);
		// rcoeffs.resize(K.ncol);

		resources.random->template fill<std::mt19937,std::uniform_int_distribution<int>,RingLike>(
			RNG, intuniform, z
		);

		return SparseRightMultiplication<RingLike>(K, z, R, resources);
	}


	template <typename RingLike>
	inline SparseVector<RingLike> submatrixKernelSample(
		SparseMatrix<RingLike> coboundary,
		SparseVector<RingLike>& kernelCoefficients,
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
		return randomLinearCombination<RingLike>(kernel, kernelCoefficients, R, intuniform, RNG, resources);
	}

	template <typename RingLike>
	inline std::vector<int> nonzeroIndices(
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
	inline std::vector<int> nonzeroIndices(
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
