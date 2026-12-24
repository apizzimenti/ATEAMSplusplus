
#pragma once

#include "ATEAMS++/common.h"

namespace ATEAMS::arithmetic {

	/** @cond */

	template <typename RingLike, typename Container>
	static inline void _vectorRescale(
		SparseVector<RingLike>& u,
		const typename RingLike::dtype& a,
		const Container& multiplication
	) {
		if (a == 1) return;
		for (size_t i=0; i < u._nnz; i++) u.entries[i] = multiplication[a][u.entries[i]];
	}

	template <typename RingLike, typename Container>
	static void _vectorAdd(
		SparseVector<RingLike>& u,
		const SparseVector<RingLike>& v,
		const Container& addition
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
				auto entry = addition[u[left-1]][v[right-1]];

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


	template <typename RingLike, typename Container>
	static inline int _vectorAddAndMultiply(
		SparseVector<RingLike>& u,
		const SparseVector<RingLike>& v,
		const typename RingLike::dtype& a,
		const Container& addition,
		const Container& multiplication
	) {
		if (v.nnz() == 0) return 0;

		if (u.nnz() == 0) {
			u = v;
			_vectorRescale<RingLike>(u, a, multiplication);
			return 0;
		}

		const size_t na = a;
		size_t left = u.nnz();
		size_t right = v.nnz();
		const size_t newout = left + right;
		size_t out = newout;

		// Preallocate enough space to accommodate all entries in both vectors
		if (u.alloc() < out) u.reserve(out);
		u.resize(out);

		while (left > 0 && right > 0) {
			// If we're pointing to the same index...
			if (u(left-1) == v(right-1)) {
				// ... do the multiplication...
				auto entry = addition[u[left-1]][multiplication[na][v[right-1]]];

				// ... and we get a nonzero entry, then the index of this entry
				// is the same as in the original vector, and the entry is the
				// result of the arithmetic; we then decrement the `out` pointer...
				if (entry != 0) {
					u(out - 1) = u(left - 1);
					u[out - 1] = entry;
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
				u[out-1] = multiplication[na][v[right-1]];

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
			u[out-1] = multiplication[na][v[right-1]];
			right--;
			out--;
		}

		const size_t res_nnz = newout - out;
		const size_t gap = out - left;

		if (gap != 0) {
			std::memmove(u.indices + left, u.indices + out, res_nnz * sizeof(INDEX));
			std::memmove(u.entries + left, u.entries + out, res_nnz * sizeof(typename RingLike::dtype));
		}

		u.resize(left + res_nnz);

		if (u.alloc() > 4 * u.nnz()) u.reserve(2 * u.nnz());

		return 0;
	}
	/** @endcond */


	template <typename RingLike>
	using Arithmetic = SparseRREF::Arithmetic<typename RingLike::dtype,INDEX>;

	#if defined(ATEAMS_LOOP_CONFIG) && defined(ATEAMS_ARITHMETIC)
		template <typename RingLike>
		struct Hardcoded: public Arithmetic<RingLike> {
			public:
				using T = typename RingLike::dtype;
				using ATable = StaticTable<T,ATEAMS_FINITE_MODULUS>;
				using ALookup = StaticLookup<T,ATEAMS_FINITE_MODULUS>;

				static inline constexpr const ATable ADDITION = ATEAMS_FINITE_ADDITION;
				static inline constexpr const ATable MULTIPLICATION = ATEAMS_FINITE_MULTIPLICATION;
				static inline constexpr const ALookup NEGATION = ATEAMS_FINITE_NEGATION;
				static inline constexpr const ALookup INVERSION = ATEAMS_FINITE_INVERSION;

				Hardcoded() { };

				inline T add(
					const T& a,
					const T& b,
					const AbstractRing& F
				) const override final { return ADDITION[a][b]; }

				inline T subtract(
					const T& a,
					const T& b,
					const AbstractRing& F
				) const override final { return ADDITION[a][NEGATION[b]]; }

				inline T multiply(
					const T& a,
					const T& b,
					const AbstractRing& F
				) const override final { return MULTIPLICATION[a][b]; }

				inline T multiply(
					const T& a,
					const T& b,
					const T& precomp,
					const AbstractRing& F
				) const override final { return MULTIPLICATION[a][b]; }

				inline T negate(const T& a, const AbstractRing& F) const override final {
					return NEGATION[a];
				}

				inline T invert(const T& a, const AbstractRing& F) const override final {
					return INVERSION[a];
				}

				inline void vectorRescale(
					SparseVector<RingLike>& u,
					const T& a,
					const AbstractRing& F
				) const override final {
					_vectorRescale<RingLike,ATable>(u, a, MULTIPLICATION);
				}

				inline void vectorAdd(
					SparseVector<RingLike>& u,
					SparseVector<RingLike>& v,
					const AbstractRing& F
				) const override final {
					_vectorAdd<RingLike,ATable>(u, v, ADDITION);
				}

				inline int vectorAddAndMultiply(
					SparseVector<RingLike>& u,
					SparseVector<RingLike>& v,
					const T& a,
					const AbstractRing& F
				) const {
					return _vectorAddAndMultiply<RingLike,ATable>(
						u, v, a, ADDITION, MULTIPLICATION
					);
				}

				inline int vectorSubtractAndMultiply(
					SparseVector<RingLike>& u,
					SparseVector<RingLike>& v,
					const T& a,
					const AbstractRing& F
				) const override final {
					return vectorAddAndMultiply(u, v, NEGATION[a], F);
				}
		};
	#endif
	
	template <typename RingLike>
	struct Cached: public Arithmetic<RingLike> {
		public:
			using T = typename RingLike::dtype;

			Table<T> addition;
			Table<T> multiplication;
			Lookup<T> negation;
			Lookup<T> inversion;

			Cached() { };
			Cached(
				Table<T> addition,
				Table<T> multiplication,
				Lookup<T> negation,
				Lookup<T> inversion
			) : addition(addition),
				multiplication(multiplication),
				negation(negation),
				inversion(inversion)
			{ };

			inline T add(const T& a, const T& b, const AbstractRing& F) const override final { return this->addition[a][b]; }
			inline T subtract(const T& a, const T& b, const AbstractRing& F) const override final { return this->addition[a][this->negation[b]]; }

			inline T multiply(const T& a, const T& b, const AbstractRing& F) const override final { return this->multiplication[a][b]; }
			inline T multiply(const T& a, const T& b, const T& precomp, const AbstractRing& F) const override final { return this->multiplication[a][b]; };

			inline T negate(const T& a, const AbstractRing& F) const override final { return this->negation[a]; }
			inline T invert(const T& a, const AbstractRing& F) const override final { return this->inversion[a]; }

			inline void vectorRescale(
				SparseVector<RingLike>& u,
				const T& a,
				const AbstractRing& F
			) const override final {
				_vectorRescale<RingLike,Table<T>>(u, a, this->multiplication);
			}

			inline void vectorAdd(
				SparseVector<RingLike>& u,
				SparseVector<RingLike>& v,
				const AbstractRing& F
			) const override final {
				_vectorAdd<RingLike,Table<T>>(u, v, this->addition);
			}

			inline int vectorAddAndMultiply(
				SparseVector<RingLike>& u,
				SparseVector<RingLike>& v,
				const T& a,
				const AbstractRing& F
			) const {
				return _vectorAddAndMultiply<RingLike,Table<T>>(
					u, v, a, this->addition, this->multiplication
				);
			}

			inline int vectorSubtractAndMultiply(
				SparseVector<RingLike>& u,
				SparseVector<RingLike>& v,
				const T& a,
				const AbstractRing& F
			) const override final {
				return _vectorAddAndMultiply<RingLike,Table<T>>(
					u, v, this->negation[a], this->addition, this->multiplication
				);
			}
	};


	template <typename RingLike>
	struct Boolean: public Arithmetic<RingLike> {
		public:
			using T = typename RingLike::dtype;

			Boolean() { };

			inline T add(const T& a, const T& b, const AbstractRing& F) const override final { return a!=b; }
			inline T subtract(const T& a, const T& b, const AbstractRing& F) const override final { return add(a,b); }

			inline T multiply(const T& a, const T& b, const AbstractRing& F) const override final { return a&b; }
			inline T multiply(const T& a, const T& b, const T& precomp, const AbstractRing& F) const override final { return multiply(a,b); }

			inline T negate(const T& a, const AbstractRing& F) const override final { return a; }
			inline T invert(const T& a, const AbstractRing& F) const override final { return !a; }

			inline void vectorRescale(SparseVector<RingLike>& X, const T& a, const AbstractRing& F) const override final {
				if (!a) X.zero();
			}

			inline void vectorAdd(
				SparseVector<RingLike>& u,
				const SparseVector<RingLike>& v,
				const AbstractRing& F
			) const override final {
				sparse_vec_add<INDEX>(u, v, F);
			}

			inline int vectorSubtractAndMultiply(
				SparseVector<RingLike>& u,
				const SparseVector<RingLike>& v,
				const T& a, const AbstractRing& F
			) const override final {
				return sparse_vec_add<INDEX>(u, v, F);
			}
	};
}
