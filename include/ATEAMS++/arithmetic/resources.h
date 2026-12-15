
#ifndef ATEAMS_ARITHMETIC_OPTIONS_H
#define ATEAMS_ARITHMETIC_OPTIONS_H


#include "ATEAMS++/util.h"

#include <SparseRREF/sparse_mat.h>
#include <SparseRREF/sparse_rref.h>
#include <SparseRREF/sparse_arithmetic.h>
#include <flint/nmod.h>

#if defined(_OPENMP)
	#include <omp.h>
#endif

// #if !defined(TASK_THREAD_RATIO)
// 	#define TASK_THREAD_RATIO 16;
// #endif

#include <thread>


namespace ATEAMS::arithmetic {
	/**
	 * @brief Alias of `SparseRREF::rref_resources`.
	 */
	typedef SparseRREF::rref_option RREFOptions;

	/**
	 * @brief Alias of `SparseRREF::rref_resources`.
	 */
	typedef SparseRREF::rref_option_t RREFOptionType;

	/**
	 * @brief Alias of `SparseRREF::schur_helper_buffer` that allows for reuse.
	 */
	template <typename RingLike>
	using SchurHelperBuffer = SparseRREF::schur_helper_buffer<typename RingLike::dtype,INDEX>;

	template <typename RingLike>
	using Arithmetic = SparseRREF::Arithmetic<typename RingLike::dtype,INDEX>;

	template <typename T>
	using Table = std::vector<std::vector<T>>;

	template <typename T>
	using Lookup = std::vector<T>;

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

			inline T add(const T& a, const T& b) { return this->addition[a][b]; }
			inline T subtract(const T& a, const T& b) { return this->addition[a][this->negation[b]]; }

			inline T multiply(const T& a, const T& b) { return this->multiplication[a][b]; }
			inline T multiply(const T& a, const T& b, const T& precomp) { return this->multiply(a, b); };

			inline T negate(const T& a) { return this->negation[a]; }
			inline T invert(const T& a) { return this->inversion[a]; }

			inline void vectorRescale(SparseVector<RingLike>& X, const T& a) {
				if (a == 1) return;
				for (size_t i=0; i < X.nnz(); i++) X.entries[i] = multiply(a, X.entries[i]);
			}

			inline void vectorAdd(SparseVector<RingLike>& u, SparseVector<RingLike>& v) {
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
						auto entry = this->addition[u[left-1]][v[right-1]];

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

			inline int vectorAddAndMultiply(
				SparseVector<RingLike>& u,
				SparseVector<RingLike>& v,
				const T& a
			) {
				if (v.nnz() == 0) return 0;

				if (u.nnz() == 0) {
					u = v;
					this->vectorRescale(u, a);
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
						auto entry = this->add(
							u[left-1],
							this->multiply(na, v[right-1])
						);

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
						u[out-1] = this->multiply(na, v[right-1]);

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
					u[out-1] = this->multiply(na, v[right-1]);
					right--;
					out--;
				}

				const size_t res_nnz = newout - out;
				const size_t gap = out - left;

				if (gap != 0) {
					std::memmove(u.indices + left, u.indices + out, res_nnz * sizeof(INDEX));
					std::memmove(u.entries + left, u.entries + out, res_nnz * sizeof(T));
				}

				u.resize(left + res_nnz);

				if (u.alloc() > 4 * u.nnz()) u.reserve(2 * u.nnz());

				return 0;
			}

			inline int vectorSubtractAndMultiply(
				SparseVector<RingLike>& u,
				SparseVector<RingLike>& v,
				const T& a
			) {
				return this->vectorAddAndMultiply(u, v, this->negate(a));
			}
	};


	template <typename RingLike>
	struct Boolean: public Arithmetic<RingLike> {
		public:
			using T = typename RingLike::dtype;

			Boolean() { };

			inline T add(const bool& a, const bool& b) { return a!=b; }
			inline T subtract(const bool& a, const bool& b) { return add(a,b); }

			inline T multiply(const bool& a, const bool& b) { return a&b; }
			inline T multiply(const bool& a, const bool& b, const bool& precomp) { return multiply(a,b); }

			inline T negate(const bool& a) { return a; }
			inline T invert(const bool& a) { return a == false; }

			inline void vectorRescale(SparseVector<RingLike>& X, const bool& a) {
				if (a == false) X.zero();
			}

			inline void vectorAdd(SparseVector<RingLike>& u, SparseVector<RingLike>& v) {
				sparse_vec_add<INDEX>(u, v, this->F);
			}

			inline int vectorSubtractAndMultiply(
				SparseVector<RingLike>& u,
				SparseVector<RingLike>& v,
				const T& a
			) {
				this->vectorAdd(u, v);
				return 0;
			}
	};


	template <typename RingLike>
	class SparseRREFHelpers {
		public:
			bool SHBIsInitialized = false;
			SchurHelperBuffer<RingLike> SHB;

			SparseRREFHelpers() { };

			void initializeSHB(int threads, int columns) {
				this->SHB.alloc(threads, columns);
				this->SHBIsInitialized = true;
			}
	};

	/**
	 * @struct SerialContainers
	 * @brief Reusable containers for serial persistence computation. See
	 * @ref ATEAMS::topology::persistence::twist.
	 * 
	 * @var SerialContainers::marked
	 * 	Set for marking cycle-inducing cells.
	 * 
	 * @var SerialContainers::lookup
	 * 	Lookup table for youngest chains sharing a face.
	 */
	struct SerialContainers {
		public:
			std::set<int> marked;
			std::vector<int> lookup;

			/**
			 * @brief Constructs the lookup table.
			 * 
			 * @param cells Number of cells in the complex.
			 */
			void build(int cells) {
				this->lookup = std::vector<int>(cells, 0);
			}

			/**
			 * @brief Flushes the containers for reuse.
			 */
			inline void flush() {
				this->marked.clear();
				std::fill(this->lookup.begin(), this->lookup.end(), 0);
				// for (int t=0; t < this->lookup.size(); t++) this->lookup[t] = 0;
			}
	};

	/**
	 * @brief (Non-standard) typed parallel containers.
	 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @var TypedParallelContainers::parts
	 * 	@brief STL vector of @ref ATEAMS::SparseVector.
	 * 
	 * @var TypedParallelContainers::blocks
	 * 	@brief Number of blocks into which loops will be split; initialized to -1.
	 * 
	 * @var TypedParallelContainers::threads
	 * 	@brief Number of available system threads.
	 * 
	 * @var TypedParallelContainers::squaredThreads
	 * 	@brief Number of threads squared.
	 * 
	 * @var TypedParallelContainers::scaleFactor
	 * 	@brief Smallest possible block size.
	 */
	template <typename RingLike>
	struct TypedParallelContainers {
		public:
			std::vector<SparseVector<RingLike>> parts;
			int blocks = -1;
			int threads;
			int squaredThreads;
			int scaleFactor;

			/**
			 * @brief Setter for `threads` and `squaredThreads`.
			 * 
			 * @param threads Number of threads.
			 */
			void threading(int threads) {
				this->threads = threads;
				this->squaredThreads = threads*threads;
				this->scaleFactor = threads/2;
			}

			/**
			 * @brief Setter for `blocks`.
			 * 
			 * @param N Number of iterations in the loop (usually the number of
			 * 	rows in a matrix).
			 */
			void defaultPreferredBlocks(int N) {
				this->blocks = (N < this->threads*this->scaleFactor) ? this->threads+1 : 3*this->threads+1;
				// if (N < this->threads*this->scaleFactor) this->blocks = this->threads;
				// else this->blocks = std::max(this->squaredThreads/2, N/(this->scaleFactor/2));
			}

			/**
			 * @brief Initializes `parts`.
			 */
			void build() {
				this->parts = std::vector<SparseVector<RingLike>>(this->blocks, SparseVector<RingLike>());
			};

			/**
			 * @brief Clears vectors in `parts`.
			 */
			inline void flush() {
				for (int t=0; t<this->blocks; t++) {
					if (this->parts[t].size() > 0) this->parts[t].zero();
				}
			};

	};

	/**
	 * @struct Randomness
	 * @brief For quickly sampling lots of floats. See @ref ATEAMS::models::Bernoulli.
	 */
	struct Randomness {
		public:
			/**
			 * @brief Quickly fills the given vector with samples from the provided
			 * 	distribution.
			 * @tparam E Seeded random number generator, e.g. `std::mt19937`.
			 * @tparam D Distribution (e.g. `std::uniform_real_distribution`).
			 * @tparam T Sample data type.
			 * 
			 * @param engine (Reference to) an RNG.
			 * @param distribution (Reference to) a distribution.
			 * @param samples (Reference to) preallocated vector of samples.
			 */
			template <typename E, typename D, typename T>
			inline void fill(E& engine, D& distribution, std::vector<T>& samples) {
				std::generate(samples.begin(), samples.end(), [&]() {
					return distribution(engine);
				});
			};

			/**
			 * @brief Fills the given vector with samples from the provided
			 * 	distributions in parallel.
			 * @tparam E Seeded random number generator, e.g. `std::mt19937`.
			 * @tparam D Distribution (e.g. `std::uniform_real_distribution`).
			 * @tparam T Sample data type.
			 * 
			 * @param engines A vector of RNGs, (at least) one per thread.
			 * @param distribution A distribution.
			 * @param samples Preallocated vector of samples.
			*/
			template <typename E, typename D, typename T>
			inline void fill(std::vector<E>& engines, D& distribution, std::vector<T>& samples) {
				#pragma omp parallel for firstprivate(distribution)
				for (int t=0; t<samples.size(); t++) {
					samples[t] = distribution(engines[omp_get_thread_num()]);
				}
			};
	};

	/**
	 * @struct ParallelContainers
	 * @brief Reusable containers for parallel persistence computation. See
	 * @ref ATEAMS::topology::persistence::JIT.
	 * 
	 * @var ParallelContainers::marked
	 * 	Vector of sets for marking cycle-inducing cells. Created as a vector to
	 * 	ensure all threads write to different locations.
	 * 
	 * @var ParallelContainers::zeroed
	 * 	Allows (e.g.) @ref ATEAMS::topology::persistence::JIT to simulate the
	 * 	clearing optimization of the twist algorithm.
	 * 
	 * @var ParallelContainers::lookup
	 * 	Lookup table for youngest chains sharing a face.
	 * 
	 * @var ParallelContainers::enabled
	 * 	Is parallel computing enabled? Defaults to `true`.
	 * 
	 * @var ParallelContainers::phat
	 * 	Reusable containers for PHAT.
	 * 
	 * @var ParallelContainers::threshold
	 * 	Global container size threshold; determines whether parallelism is
	 *  used or not.
	 */
	struct ParallelContainers {
		public:
			std::vector<std::set<int>> marked;
			std::vector<int> lookup;
			std::vector<bool> zeroed;
			std::vector<int> remapping;
			int threshold = TASK_THREAD_RATIO*omp_get_max_threads();

			/**
			 * @struct PHATContainers
			 * @brief Reusable containers for PHAT.
			 * 
			 * @var PHATContainers::boundary
			 * 	Full boundary matrix.
			 * 
			 * @var PHATContainers::column
			 * 	Column.
			 * 
			 * @var PHATContainers::pairs
			 *  PHAT persistence pairs.
			 * 
			 * @var PHATContainers::ground
			 * 	Ground-truth vector.
			 * 
			 * @var PHATContainers::all
			 * 	Set for in/excluding birth/death times.
			 * 
			 */
			struct PHATContainers {
				PHATBoundaryMatrix boundary;
				PHATColumn column;
				PHATPairs pairs;
				std::vector<int> ground;
				std::set<int> all;
			} phat;

			int blocks;
			bool enabled = true;

			/**
			 * @brief Constructs data structures.
			 * 
			 * @param cells Number of cells in the complex.
			 * @param blocks Number of matrix blocks (dimensions) in the complex.
			 */
			void build(int cells, int blocks) {
				this->zeroed = std::vector<bool>(cells, false);
				this->lookup = std::vector<int>(cells, 0);
				this->marked = std::vector<std::set<int>>(blocks, std::set<int>());
			}

			/**
			 * @brief Flushes data structures for reuse.
			 */
			inline void flush() {
				for (int t=0; t < this->marked.size(); t++) this->marked[t].clear();
				std::fill(this->lookup.begin(), this->lookup.end(), 0);
				std::fill(this->zeroed.begin(), this->zeroed.end(), false);
			}

			inline bool parallel(const size_t& N) { return this->enabled && N >= this->threshold; };
	};

	/**
	 * @brief Caches finite-field arithmetic to avoid calls to FLINT.
	 * @tparam RingLike A coefficient @ref Ring, like @ref Zp or @ref Q.
	 * 
	 * @var FiniteArithmetic::add
	 * 	@brief Addition table.
	 * 
	 * @var FiniteArithmetic::multiply
	 * 	@brief Multiplication table.
	 * 
	 * @var FiniteArithmetic::negate
	 * 	@brief Negation table.
	 * 
	 * @var FiniteArithmetic::invert
	 * 	@brief Inversion table.
	 */
	template <typename RingLike>
	struct FiniteArithmetic {
		std::vector<std::vector<typename RingLike::dtype>> add;
		std::vector<std::vector<typename RingLike::dtype>> multiply;
		std::vector<typename RingLike::dtype> negate;
		std::vector<typename RingLike::dtype> invert;

		/**
		 * @brief Constructs tables.
		 * 
		 * @param R (Pointer to) a coefficient ring.
		 */
		void arithmetize(Ring* R) {
			// Create addition table.
			int c = R->characteristic;
			std::vector<std::vector<typename RingLike::dtype>> addition(c, std::vector<typename RingLike::dtype>(c, 0));

			for (int a=0; a < c; a++) {
				for (int b=0; b < c; b++) {
					addition[a][b] = (typename RingLike::dtype)((a+b) % c);
				}
			}

			// Create multiplication table.
			std::vector<std::vector<typename RingLike::dtype>> multiplication(c, std::vector<typename RingLike::dtype>(c, 0));
			for (int a=0; a < c; a++) {
				for (int b=0; b < c; b++) {
					multiplication[a][b] = (typename RingLike::dtype)((a*b) % c);
				}
			}

			// Create negation table.
			std::vector<typename RingLike::dtype> negation(c, 0);
			for (int a=0; a < c; a++) {
				negation[a] = (typename RingLike::dtype)((c-a)%c);
			}

			// Create inversion table. Fermat's little theorem!
			std::vector<typename RingLike::dtype> inversion(c, 0);
			for (int a=0; a < c; a++) {
				inversion[a] = (typename RingLike::dtype)(((int)pow(a, c-2))%c);
			}

			this->add = addition;
			this->multiply = multiplication;
			this->negate = negation;
			this->invert = inversion;
		};
	};

	/**
	 * @class ComputeResources
	 * @brief Convenience class for managing Flint and multithreading. See
	 * 	@ref ATEAMS::statistics::Chain; not something users should need.
	 * 
	 * @var ComputeResources::opt
	 * 	@brief Pointer to a @ref ATEAMS::arithmetic::ComputeResources object
	 * 	used to keep track of the thread pool and process-killing keystrokes.
	 * 
	 * @var ComputeResources::serial
	 * 	@brief Pointer to a @ref ATEAMS::arithmetic::SerialContainers, reusable
	 * 	containers for serial persistence computation.
	 * 
	 * @var ComputeResources::parallel
	 * 	@brief Pointer to a @ref ATEAMS::arithmetic::ParallelContainers, reusable
	 * 	containers for parallel persistence computation.
	 */
	template <typename RingLike>
	class ComputeResources {
		public:
			RREFOptions* opt;
			SerialContainers* serial;
			ParallelContainers* parallel;
			TypedParallelContainers<RingLike>* typed;
			FiniteArithmetic<RingLike>* arithmetic;
			Randomness* random;
			SparseRREFHelpers<RingLike>* helpers;
			Arithmetic<RingLike>* sparsemath;

			/**
			 * @brief Constructor.
			 */
			ComputeResources() {
				this->opt = new RREFOptionType;

				this->parallel = new ParallelContainers;
				this->parallel->enabled = true;

				this->typed = new TypedParallelContainers<RingLike>;
				this->serial = new SerialContainers;
				this->arithmetic = new FiniteArithmetic<RingLike>;
				this->helpers = new SparseRREFHelpers<RingLike>;
			};

			void arithmetize(Ring* R) {
				this->arithmetic->arithmetize(R);

				if constexpr (std::is_same_v<RingLike, Zp>) {
					this->sparsemath = new Cached<RingLike>(
						this->arithmetic->add,
						this->arithmetic->multiply,
						this->arithmetic->negate,
						this->arithmetic->invert
					);
				} else {
					this->sparsemath = new Boolean<RingLike>;
				}

				this->sparsemath->F = R->ring;
			}

			/**
			 * @brief Initializes a multithreaded computing environment.
			 * @returns An execution thread.
			 */
			std::thread spinUp() {
				// Set FLINT memory functions (just called once)
				Flint::set_memory_functions();

				// Reset BS::thread_pool to the number of available OpenMP threads,
				// if it exists; otherwise, use all of them.
				this->opt->pool.reset();

				// This combination of presets has given me the best performance
				// on a few different machines.
				this->opt->method = 1;
				this->opt->progress_out = nullptr;
				this->opt->verbose = false;
				this->opt->eliminate_one_nnz = false;
				this->opt->input_requires_compression = false;
				this->opt->shrink_memory = false;

				// Create typed containers, even if they aren't used.
				this->typed->threading(this->opt->pool.get_thread_count());
				
				return std::thread(key_listener, std::ref(this->opt->abort));
			};

			/**
			 * @brief "Spins down" the multithreaded computing environment.
			 * 
			 * @param listener Pointer to a `std::thread`.
			 */
			void spinDown(std::thread* listener) {
				this->opt->abort = true;
				Flint::clear_cache();
				listener->join();
			};
	};
}


#endif

