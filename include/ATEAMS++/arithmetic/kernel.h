
#ifndef ATEAMS_ARITHMETIC_KERNEL_H
#define ATEAMS_ARITHMETIC_KERNEL_H

#include "ATEAMS++/common.h"
#include "ATEAMS++/arithmetic/resources.h"

#include <vector>
#include <random>
#include <set>

namespace ATEAMS::arithmetic {
	/**
	 * @brief A uniform random linear combination of the rows of \f$K\f$,
	 * typically the kernel of a reduced coboundary matrix \f$\delta^{d-1}\f$.
	 * See the implementation of @ref ATEAMS::arithmetic::submatrixKernelSample.
	 * 
	 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @param K Kernel.
	 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
	 * @param intuniform Uniform distribution over integers \f$[0, p)\f$.
	 * @param RNG Mersenne twister PRNG.
	 * 
	 * @return (Sparse) uniform vector in \f$\ker(\delta^{d-1})\f$.
	 */
	template <typename RingLike>
	inline SparseVector<RingLike> randomLinearCombination(
		SparseMatrix<RingLike>& K,
		SparseVector<RingLike>& z,
		Ring* R,
		std::uniform_int_distribution<int>& intuniform,
		std::mt19937& RNG
	);
	
	/**
	 * @brief Draws a cochain \f$f\f$ at uniform random from \f$\delta^{d-1}\f$
	 * such that \f$f\f$ is a cocycle on the \f$d\f$-cells corresponding to
	 * the rows not in `exclude`. See the implementations of
	 * @ref ATEAMS::models::SwendsenWang or @ref ATEAMS::models::InvadedCluster
	 * for usage.
	 * 
	 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @param coboundary Coboundary matrix \f$\delta^{d-1}\f$. See @ref ATEAMS::complexes::BoundaryData.
	 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
	 * @param exclude Row indices to exclude.
	 * @param intuniform Uniform distribution over integers \f$[0, p)\f$.
	 * @param RNG Mersenne twister PRNG.
	 * @param resources Reference to a @ref arithmetic::ComputeResources instance.
	 * @param DEBUG _(Optional, default `false`)_ Are we debugging the arithmetic?
	 * 
	 * @return (Sparse) uniform vector in \f$\ker(\delta^{d-1})\f$.
	 */
	template <typename RingLike>
	inline SparseVector<RingLike> submatrixKernelSample(
		SparseMatrix<RingLike> coboundary,
		SparseVector<RingLike>& kernelCoefficients,
		Ring* R,
		std::vector<int> exclude,
		std::uniform_int_distribution<int>& intuniform,
		std::mt19937& RNG,
		ComputeResources<RingLike>& resources,
		bool DEBUG=false
	);

	/**
	 * @brief Performs the matrix multiplication \f$Ax = y\f$ and returns the
	 *  indices of nonzero entries in \f$y\f$. See @ref ATEAMS::models::SwendsenWang
	 * 	or @ref ATEAMS::models::InvadedCluster for usage.
	 * 
	 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @param A Matrix, usually a coboundary.
	 * @param x Vector, usuall a cochain.
	 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @returns A vector of indices of the multiplication \f$Ax = y\f$ with nonzero
	 * 	entries.
	 */
	template <typename RingLike>
	inline std::vector<int> nonzeroIndices(
		SparseMatrix<RingLike>& A,
		SparseVector<RingLike>& x,
		Ring* R
	);


	/**
	 * @brief Performs the matrix multiplication \f$Ax = y\f$ and returns the
	 *  indices of nonzero entries in \f$y\f$. This overload performs the
	 * 	multiplication in parallel using the @p resource thread pool. See
	 * 	@ref ATEAMS::models::SwendsenWang or @ref ATEAMS::models::InvadedCluster for usage.
	 * @overload
	 * 
	 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @param A Matrix, usually a coboundary.
	 * @param x Vector, usuall a cochain.
	 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
	 * @param resources A @ref arithmetic::ComputeResources instance.
	 * 
	 * @returns A vector of indices of the multiplication \f$Ax = y\f$ with nonzero
	 * 	entries.
	 */
	template <typename RingLike>
	inline std::vector<int> nonzeroIndices(
		SparseMatrix<RingLike>& A,
		SparseVector<RingLike>& x,
		Ring* R,
		ComputeResources<RingLike>& resources
	);
}

#include "ATEAMS++/arithmetic/kernel.tpp"

#endif
