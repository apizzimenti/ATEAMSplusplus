
#ifndef ATEAMS_ARITHMETIC_H
#define ATEAMS_ARITHMETIC_H

#include <SparseRREF/sparse_mat.h>
#include <SparseRREF/sparse_vec.h>
#include <SparseRREF/scalar.h>

#include "ATEAMS++/arithmetic/resources.h"
#include "ATEAMS++/arithmetic/helpers.h"

namespace ATEAMS {
	/**
	 * @brief Sparse, finite-field linear algebra and support routines.
	 */
	namespace arithmetic {

		/**
		 * @brief Sparse vector dot product \f$u \cdot v\f$ for vectors over a
		 * @ref ATEAMS::Ring.
		 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
		 * 
		 * @param u Vector.
		 * @param v Vector.
		 * @param R (Pointer to) a coefficient @ref Ring \f$R\f$, like @ref Zp or @ref Q.
		 * 
		 * @returns \f$(u \cdot v) \in R\f$.
		 */
		template <typename RingLike>
		inline typename RingLike::dtype SparseVectorDot(
			SparseVector<RingLike>& u,
			const SparseVector<RingLike>& v,
			Ring* R
		) {
			return sparse_vec_dot<INDEX, typename RingLike::dtype>(u, v, R->ring);
		};


		/**
		 * @brief Sparse vector dot product \f$u \cdot v\f$ for vectors over a
		 * @ref ATEAMS::Ring using cached arithmetic.
		 * 
		 * @param u Vector.
		 * @param v Vector.
		 * @param R (Pointer to) a coefficient @ref Ring \f$R\f$, like @ref Zp or @ref Q.
		 * @param resources Compute resources.
		 * 
		 * @returns \f$(u \cdot v) \in R\f$.
		 */
		template <typename RingLike>
		inline typename RingLike::dtype SparseVectorDot(
			const SparseVector<RingLike>& u,
			const SparseVector<RingLike>& v,
			Ring* R,
			ComputeResources<RingLike>& resources
		) {
			using T = typename RingLike::dtype;

			// If either vector is zero, return zero.
			if (u.nnz() == 0 || v.nnz() == 0) return 0;

			size_t up = 0, vp = 0;
			T r = 0, rr, m;

			auto uend = u.indices + u.nnz();
			auto vend = v.indices + v.nnz();

			// While the pointers haven't reached the ends of the vectors...
			while (up < u.nnz() && vp < v.nnz()) {
				// ... if the pointers point to the same indices, multiply the
				// entries and add them to the accumulator...
				if (u(up) == v(vp)) {
					m = resources.arithmetic->multiply[u[up]][v[vp]];
					r = resources.arithmetic->add[r][m];
					up++;
					vp++;
				} else if (u(up) < v(vp)) {
					up = std::lower_bound(u.indices+up, uend, v(vp)) - u.indices;
				} else {
					vp = std::lower_bound(v.indices+vp, vend, u(up)) - v.indices;
				}
			}

			return r;
		}


		/**
		 * @overload
		 * @brief Sparse vector dot product \f$u \cdot v\f$ for vectors over a
		 * @ref ATEAMS::Ring using cached arithmetic. Template specialization for
		 * @ref ATEAMS::Z2.
		 * 
		 * @param u Vector.
		 * @param v Vector.
		 * @param R (Pointer to) a coefficient @ref Ring \f$R\f$, like @ref Zp or @ref Q.
		 * @param resources Compute resources.
		 * 
		 * @returns \f$(u \cdot v) \in R\f$.
		 */
		template <>
		inline bool SparseVectorDot<Z2>(
			const SparseVector<Z2>& u,
			const SparseVector<Z2>& v,
			Ring* R,
			ComputeResources<Z2>& resources
		) {
			// If either vector is zero, return zero.
			if (u.nnz() == 0 || v.nnz() == 0) return false;

			size_t up = 0, vp = 0;
			bool r = false;

			auto uend = u.indices + u.nnz();
			auto vend = v.indices + v.nnz();

			while (up < u.nnz() && vp < v.nnz()) {
				if (u(up) == v(vp)) {
					r = !r;
					up++;
					vp++;
				} else if (u(up) < v(vp)) up = std::lower_bound(u.indices+up, uend, v(vp)) - u.indices;
				else vp = std::lower_bound(v.indices+vp, vend, u(up)) - v.indices;
			}

			return r;
		}


		/**
		 * @brief Sparse vector addition \f$ \vec u + \vec v \f$ for vectors over a
		 * @ref ATEAMS::Ring
	 	 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
		 * 
		 * @param u Vector.
		 * @param v Vector.
		 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
		 * @param resources Computing resources with cached arithmetic tables.
		 */
		template <typename RingLike>
		inline void SparseVectorAddition(
			SparseVector<RingLike>& u,
			SparseVector<RingLike>& v,
			Ring* R,
			ComputeResources<RingLike>& resources
		) {
			// If one of the vectors is zero, just return.
			if (v.nnz() == 0) return;
			if (u.nnz() == 0) return;

			// Start from the largest index of each vector.
			size_t left = u.nnz();
			size_t right = v.nnz();
			size_t out = u.nnz() + v.nnz();

			// Preallocate enough space to accommodate all entries in both vectors.
			if (u.alloc() < out) u.reserve(out);
			u.resize(out);

			while (left > 0 && right > 0) {
				// If we're pointing to the same index...
				if (u(left-1) == v(right-1)) {
					auto entry = resources.arithmetic->add[u[left-1]][v[right-1]];

					// ... and we get a nonzero entry, then the index of this entry
					// is the same as in the original vector, and the entry is the
					// result of the arithmetic; we then decrement the `out` pointer...
					if (entry != 0) {
						u(out-1) = u(left-1);
						u[out-1] = entry;
						out--;
					}

					// ... and decrement both left and right pointers, since we
					// found a result in both.
					left--;
					right--;
				}
				
				// If we *aren't* pointing at the same index, and the index on the
				// left is smaller than the index on the right...
				else if (u(left-1) < v(right-1)) {
					// ... then we set the index of this entry in the output vector
					// to the index of the one on the right (since this preserves
					// the order), then set the entry...
					u(out-1) = v(right-1);
					u[out-1] = v[right-1];

					// ... then decrement the right pointer and the out pointer,
					// since they track together in this case.
					right--;
					out--;
				}

				// Otherwise, the index on the right is smaller than the one on
				// the left, and we do the same thing as the "else if" from above
				// but with the roles reversed.
				else {
					u(out-1) = u(left-1);
					u[out-1] = u[left-1];
					left--;
					out--;
				}
			}

			// Then, while the right pointer is still bigger than zero, write
			// the remaining entries into the vector.
			while (right > 0) {
				u(out-1) = v(right-1);
				u[out-1] = v[right-1];
				right--;
				out--;
			}

			// Zero out the remaining entries, if there are any.
			// #pragma omp parallel for default(shared) schedule(static)
			for (size_t i=left; i < out; i++) u[i] = 0;

			// Canonicalize.
			u.canonicalize();
		}

		/**
		 * @brief Template specialization; sparse vector addition \f$ \vec u + \vec v \f$
		 * for vectors over @ref ATEAMS::Z2.
	 	 * @tparam None.
		 * 
		 * @param u Vector.
		 * @param v Vector.
		 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
		 * @param resources Computing resources with cached arithmetic tables.
		 */
		template <>
		inline void SparseVectorAddition<Z2>(
			SparseVector<Z2>& u,
			SparseVector<Z2>& v,
			Ring* R,
			ComputeResources<Z2>& resources
		) {
			sparse_vec_add<INDEX>(u, v, R->ring);
		}

		/**
		 * @brief Sparse (right) matrix multiplication \f$ A \vec x \f$.
		 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
		 * 
		 * @param A Matrix.
		 * @param x Vector.
		 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
		 * 
		 * @returns \f$ \vec y = A \vec x \f$.
		 */
		template <typename RingLike>
		inline SparseVector<RingLike> SparseRightMultiplication(
			SparseMatrix<RingLike>& A,
			SparseVector<RingLike>& x,
			Ring* R
		) {
			return sparse_mat_dot_sparse_vec<typename RingLike::dtype,INDEX>(
				A, x, R->ring
			);
		};

		template<typename RingLike>
		inline void SparseRightMultiplication(
			SparseMatrix<RingLike>& A,
			SparseVector<RingLike>& x,
			SparseVector<RingLike>& r,
			Ring* R,
			ComputeResources<RingLike>& resources
		) {
			OpenMPSparseRightMultiplication(A, x, r, R, resources);
		}


		template<typename RingLike>
		inline SparseVector<RingLike> SparseRightMultiplication(
			SparseMatrix<RingLike>& A,
			SparseVector<RingLike>& x,
			Ring* R,
			ComputeResources<RingLike>& resources
		) {
			return OpenMPSparseRightMultiplication(A, x, R, resources);
		}


		/**
		 * @brief Sparse (right) matrix multiplication \f$ A \vec x \f$, performed
		 * 	by computing dot products \f$A_i \cdot \vec x\f$ in parallel. Uses
		 *  OpenMP.
		 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
		 * 
		 * @param A Matrix.
		 * @param x Input vector.
		 * @param r Output vector.
		 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
		 * @param resources Compute resources.
		 * 
		 * @returns \f$ \vec y = A \vec x \f$.
		 */
		template <typename RingLike>
		inline void OpenMPSparseRightMultiplication(
			SparseMatrix<RingLike>& A,
			SparseVector<RingLike>& x,
			SparseVector<RingLike>& r,
			Ring* R,
			ComputeResources<RingLike>& resources
		) {
			#ifndef NDEBUG
				std::cerr << "... reserving space in `r`..." << std::endl;
			#endif

			r.zero();
			r.reserve(A.rows.size(), false);
			r.resize(A.rows.size());

			#ifndef NDEBUG
				std::cerr << "... multiplying..." << std::endl;
			#endif

			#pragma omp parallel for schedule(runtime) if(resources.parallel->parallel(A.nrow))
			for (int i=0; i < A.rows.size(); i++) {
				r(i) = i;
				r[i] = arithmetic::SparseVectorDot<RingLike>(A.rows[i], x, R, resources);
			}

			#ifndef NDEBUG
				std::cerr << "... compressing..." << std::endl;
			#endif
			// OPT: necessary to compress?
			r.compress();
		}

		/**
		 * @brief Sparse (right) matrix multiplication \f$ A \vec x \f$, performed
		 * 	by computing dot products \f$A_i \cdot \vec x\f$ in parallel. Uses
		 *  OpenMP.
		 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
		 * 
		 * @param A Matrix.
		 * @param x Vector.
		 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
		 * @param resources Compute resources.
		 * 
		 * @returns \f$ \vec y = A \vec x \f$.
		 */
		template <typename RingLike>
		inline SparseVector<RingLike> OpenMPSparseRightMultiplication(
			SparseMatrix<RingLike>& A,
			SparseVector<RingLike>& x,
			Ring* R,
			ComputeResources<RingLike>& resources
		) {
			SparseVector<RingLike> r;
			OpenMPSparseRightMultiplication<RingLike>(A, x, r, R, resources);
			return r;
		}


		/**
		 * @deprecated OpenMP is better.
		 * @brief Sparse (right) matrix multiplication \f$ A \vec x \f$, performed
		 * 	by computing dot products \f$A_i \cdot \vec x\f$ in parallel. Uses
		 *  `BS::thread_pool`.
		 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
		 * 
		 * @param A Matrix.
		 * @param x Vector.
		 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
		 * @param resources Compute resources.
		 * 
		 * @returns \f$ \vec y = A \vec x \f$.
		 */
		template <typename RingLike>
		inline SparseVector<RingLike> PoolSparseRightMultiplication(
			SparseMatrix<RingLike>& A,
			SparseVector<RingLike>& x,
			Ring* R,
			ComputeResources<RingLike>& resources
		) {
			// If parallelism isn't enabled, kick to the other version.
			if (!resources.parallel->enabled) return SparseRightMultiplication<RingLike>(A, x, R);

			// If we haven't yet decided on a preferred number of blocks, let's
			// compute that now.
			if (resources.typed->blocks < 0) {
				resources.typed->defaultPreferredBlocks(A.rows.size());
				resources.typed->build();
			}

			SparseVector<RingLike> r;
			r.reserve(A.rows.size());
			r.resize(A.rows.size());

			// Compute the dot products in parallel.
			resources.opt->pool.detach_loop(
				0, A.rows.size(), [&](const int i) {
					r(i) = i;
					r[i] = arithmetic::SparseVectorDot<RingLike>(A.rows[i], x, R);
				}
			);
			// resources.opt->pool.detach_blocks(
			// 	0, A.rows.size(),
			// 	[&](const size_t start, const size_t end) {
			// 		if (resources.opt->abort) return;

			// 		// Loop over each block.
			// 		for (int i=start; i < end; i++) {
			// 			r(i) = i;
			// 			r[i] = arithmetic::SparseVectorDot<RingLike>(A.rows[i], x, R);
			// 			// r = arithmetic::SparseVectorDot<RingLike>(A.rows[i], x, R);
			// 			// if (r > 0) resources.typed->parts[tid].push_back((INDEX)i, r);
			// 		}
			// 	},
			// 	resources.typed->blocks
			// );
			resources.opt->pool.wait();

			// Reconstitute the vector.
			// SparseVector<RingLike> r;

			// for (int j=0; j < resources.typed->parts.size(); j++) {
			// 	// Skip this row if there's nothing in it.
			// 	if (resources.typed->parts[j].size() < 1) continue;

			// 	for (int k=0; k < resources.typed->parts[j].size(); k++) {
			// 		r.push_back(resources.typed->parts[j](k), resources.typed->parts[j][k]);
			// 	}
			// }
			r.compress();
			// resources.typed->flush();

			return r;
		}

		/**
		 * @brief Given a (sparse) vector \f$\vec x\f$ and scalar \f$a\f$, computes
		 * 	\f$a \vec x\f$.
		 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
		 * 
		 * @param a Scalar..
		 * @param x Vector.
		 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
		 * @param resources Compute resources.
		 */
		template <typename RingLike>
		inline void SparseVectorRescaling(
			typename RingLike::dtype a,
			SparseVector<RingLike>& x,
			Ring* R,
			ComputeResources<RingLike>& resources
		) {
			// This loop should get vectorized, no need to parallelize.
			for (int t=0; t < x.size(); t++) {
				x[t] = resources.arithmetic->multiply[x[t]][a];
			}
		}

		/**
		 * @brief Computes the reduced row echelon form \f$ \RREF(A) \f$.
		 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
		 * 
		 * @param A Matrix.
		 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
		 * @param resources Multithreaded computing resources.
		 * 
		 * @returns \f$ \RREF(A) \f$.
		 */
		template <typename RingLike>
		inline SparsePivots SparseMatrixRREF(
			SparseMatrix<RingLike>& A,
			Ring* R,
			ComputeResources<RingLike>& resources
		) {
			// Initialize the reusable SparseRREF Schur buffer if it isnt' already.
			if (!resources.helpers->SHBIsInitialized) {
				resources.helpers->initializeSHB(omp_get_max_threads(), A.ncol);
			}

			return SparseRREF::sparse_mat_rref<typename RingLike::dtype,INDEX>(
				A, R->ring, resources.opt, resources.helpers->SHB, resources.sparsemath
			);
		};

		/**
		 * @brief Computes \f$ \ker(A) \f$, where \f$A\f$ is in reduced row
		 * 	echelon form.
		 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
		 * 
		 * @param A Matrix.
		 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
		 * @param pivots Pivot indices of \f$ A \f$.
		 * @param resources Multithreaded computing resources.
		 * 
		 * @returns \f$ \ker(A) \f$.
		 */
		template <typename RingLike>
		inline SparseMatrix<RingLike> SparseMatrixRREFKernel(
			SparseMatrix<RingLike>& A,
			Ring* R,
			SparsePivots& pivots,
			ComputeResources<RingLike>& resources
		) {
			return SparseRREF::sparse_mat_rref_kernel<typename RingLike::dtype,INDEX>(
				A,
				pivots,
				R->ring,
				resources.opt
			);
		};


		/**
		 * @brief Computes \f$ \ker(\RREF(A)) \f$.
		 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
		 * 
		 * @param A Matrix.
		 * @param R (Pointer to) a coefficient @ref Ring, like @ref Zp or @ref Q.
		 * @param resources Multithreaded computing resources.
		 * 
		 * @returns \f$ \ker(\RREF(A)) \f$.
		 */
		template <typename RingLike>
		inline SparseMatrix<RingLike> SparseMatrixKernel(
			SparseMatrix<RingLike>& A,
			Ring* R,
			ComputeResources<RingLike>& resources
		) {
			// Initialize the reusable SparseRREF Schur buffer if it isnt' already.
			if (!resources.helpers->SHBIsInitialized) {
				resources.helpers->initializeSHB(
					resources.opt->pool.get_thread_count(), A.ncol
				);
			}

			SparsePivots pivots = SparseMatrixRREF<RingLike>(A, R, resources);
			return SparseMatrixRREFKernel<RingLike>(A, R, pivots, resources);
		};
	};
}

#include "ATEAMS++/arithmetic/kernel.h"

#endif

