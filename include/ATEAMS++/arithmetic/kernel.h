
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
	 * See the implementation of @ref ATEAMS::arithmetic::SubmatrixKernelSample.
	 * Base implementation.
	 * 
	 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @param K Basis for a matrix kernel.
	 * @param r Output vector; a uniform random sample from \f$K\f$.
	 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
	 * @param intuniform Uniform distribution over integers \f$[0, p)\f$.
	 * @param RNGs Mersenne twister PRNGs.
	 * @param resources Reference to a @ref arithmetic::ComputeResources instance.
	 */
	template <typename RingLike>
	inline void RandomLinearCombination(
		SparseMatrix<RingLike>& K,
		SparseVector<RingLike>& r,
		Ring* R,
		std::uniform_int_distribution<int>& intuniform,
		std::vector<std::mt19937>& RNGs,
		ComputeResources<RingLike>& resources
	);


	/**
	 * @brief A uniform random linear combination of the rows of \f$K\f$,
	 * typically the kernel of a reduced coboundary matrix \f$\delta^{d-1}\f$.
	 * See the implementation of @ref ATEAMS::arithmetic::SubmatrixKernelSample.
	 * 
	 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @param K Kernel.
	 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
	 * @param intuniform Uniform distribution over integers \f$[0, p)\f$.
	 * @param RNG Mersenne twister PRNG.
	 * @param resources Reference to a @ref arithmetic::ComputeResources instance.
	 */
	template <typename RingLike>
	inline SparseVector<RingLike> RandomLinearCombination(
		SparseMatrix<RingLike>& K,
		Ring* R,
		std::uniform_int_distribution<int>& intuniform,
		std::mt19937& RNG,
		ComputeResources<RingLike>& resources
	);

	/**
	 * @overload
	 * @brief A uniform random linear combination of the rows of \f$K\f$,
	 * typically the kernel of a reduced coboundary matrix \f$\delta^{d-1}\f$.
	 * See the implementation of @ref ATEAMS::arithmetic::SubmatrixKernelSample.
	 * 
	 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @param K Kernel.
	 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
	 * @param intuniform Uniform distribution over integers \f$[0, p)\f$.
	 * @param RNGs Mersenne twister PRNGs.
	 * @param resources Reference to a @ref arithmetic::ComputeResources instance.
	 * 
	 * @return (Sparse) uniform vector in \f$\ker(\delta^{d-1})\f$.
	 */
	template <typename RingLike>
	inline SparseVector<RingLike> RandomLinearCombination(
		SparseMatrix<RingLike>& K,
		Ring* R,
		std::uniform_int_distribution<int>& intuniform,
		std::vector<std::mt19937>& RNGs,
		ComputeResources<RingLike>& resources
	);

	/**
	 * @brief Draws a cochain \f$f\f$ at uniform random from \f$\delta^{d-1}\f$
	 * such that \f$f\f$ is a cocycle on the \f$d\f$-cells corresponding to
	 * the rows with indices in `include`. See the implementations of
	 * @ref ATEAMS::models::SwendsenWang or @ref ATEAMS::models::InvadedCluster
	 * for usage. Base implementation.
	 * 
	 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @param A Sparse matrix, usually a coboundary.
	 * @param sample Output vector.
	 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
	 * @param include Row indices to include.
	 * @param intuniform Uniform distribution over integers \f$[0, p)\f$.
	 * @param RNGs Mersenne twister PRNGs.
	 * @param resources Reference to a @ref arithmetic::ComputeResources instance.
	 * @param DEBUG _(Optional, default `false`)_ Are we debugging the arithmetic?
	 */
	template <typename RingLike>
	inline void SubmatrixKernelSample(
		SparseMatrix<RingLike>& A,
		SparseVector<RingLike>& sample,
		Ring* R,
		std::vector<int>& include,
		std::uniform_int_distribution<int>& intuniform,
		std::vector<std::mt19937>& RNGs,
		ComputeResources<RingLike>& resources,
		bool DEBUG=false
	);
	
	/**
	 * @overload
	 * @brief Draws a cochain \f$f\f$ at uniform random from \f$\delta^{d-1}\f$
	 * such that \f$f\f$ is a cocycle on the \f$d\f$-cells corresponding to
	 * the rows with indices in `include`. See the implementations of
	 * @ref ATEAMS::models::SwendsenWang or @ref ATEAMS::models::InvadedCluster
	 * for usage.
	 * 
	 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @param A Sparse matrix, usually a coboundary.
	 * @param sample Vector to which the sample will be written.
	 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
	 * @param include Row indices to include.
	 * @param intuniform Uniform distribution over integers \f$[0, p)\f$.
	 * @param RNG Mersenne twister PRNG.
	 * @param resources Reference to a @ref arithmetic::ComputeResources instance.
	 * @param DEBUG _(Optional, default `false`)_ Are we debugging the arithmetic?
	 */
	template <typename RingLike>
	inline SparseVector<RingLike> SubmatrixKernelSample(
		SparseMatrix<RingLike>& A,
		SparseVector<RingLike>& sample,
		Ring* R,
		std::vector<int>& include,
		std::uniform_int_distribution<int>& intuniform,
		std::mt19937& RNG,
		ComputeResources<RingLike>& resources,
		bool DEBUG=false
	);

	/**
	 * @overload
	 * @brief Draws a cochain \f$f\f$ at uniform random from \f$\delta^{d-1}\f$
	 * such that \f$f\f$ is a cocycle on the \f$d\f$-cells corresponding to
	 * the rows with indices in `include`. See the implementations of
	 * @ref ATEAMS::models::SwendsenWang or @ref ATEAMS::models::InvadedCluster
	 * for usage.
	 * 
	 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @param A Sparse matrix, usually a coboundary.
	 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
	 * @param include Row indices to include.
	 * @param intuniform Uniform distribution over integers \f$[0, p)\f$.
	 * @param RNGs Mersenne twister PRNGs.
	 * @param resources Reference to a @ref arithmetic::ComputeResources instance.
	 * @param DEBUG _(Optional, default `false`)_ Are we debugging the arithmetic?
	 * 
	 * @return (Sparse) uniform vector in \f$\ker(\delta^{d-1})\f$.
	 */
	template <typename RingLike>
	inline SparseVector<RingLike> SubmatrixKernelSample(
		SparseMatrix<RingLike>& A,
		Ring* R,
		std::vector<int>& include,
		std::uniform_int_distribution<int>& intuniform,
		std::vector<std::mt19937>& RNGs,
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
	 * @param nonzero Vector for storing indices of the multiplication \f$Ax = y\f$
	 * 	with nonzero entries.
	 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
	 */
	template <typename RingLike>
	inline void NonzeroIndices(
		SparseMatrix<RingLike>& A,
		SparseVector<RingLike>& x,
		std::vector<int>& nonzero,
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
	 * @param nonzero Vector for storing indices of the multiplication \f$Ax = y\f$
	 * 	with nonzero entries.
	 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
	 * @param resources A @ref arithmetic::ComputeResources instance.
	 */
	template <typename RingLike>
	inline void NonzeroIndices(
		SparseMatrix<RingLike>& A,
		SparseVector<RingLike>& x,
		std::vector<int>& nonzero,
		Ring* R,
		ComputeResources<RingLike>& resources
	);
}

#include "ATEAMS++/arithmetic/kernel.tpp"

#endif
