
#ifndef ATEAMS_MODELS_SWENDSENWANG_T
#define ATEAMS_MODELS_SWENDSENWANG_T

#ifndef ATEAMS_MODELS_SWENDSENWANG_H
#error __FILE__ should only be included from models/SwendsenWang.h.
#endif

#include "ATEAMS++/util.h"
#include "ATEAMS++/common.h"
#include "ATEAMS++/models/SwendsenWang.h"
#include "ATEAMS++/arithmetic/arithmetic.h"

#include <SparseRREF/sparse_vec.h>

#include <random>
#include <algorithm>
#include <cassert>
#include <execution>


namespace ATEAMS {
	namespace models {

		template <typename RingLike>
		SwendsenWang<RingLike>::State SwendsenWang<RingLike>::sample(
			int t,
			SwendsenWang<RingLike>::State& state,
			arithmetic::ComputeResources<RingLike>& resources
		) {
			// Compute the temperature and probability of including particular (d-1)-cells.
			double temp = this->temperatureFunction(state.t),
				p = 1-exp(temp);

			// If we're debugging, check that the inclusion probability is actually within
			// acceptable parameters.
			if (this->DEBUG) {
				cerr << std::format("verifying 0 ≤ {} ≤ 1", p) << endl;
				assert((0 <= p) && (p <= 1));
			}

			int d = this->dimension,
				N = this->complex->Cells[d],
				satisfied;

			// Perform independent Bernoulli trials over each (d-1)-cell to decide whether
			// it gets included in the computation. We do this in steps: given a
			// cochain f and the dth coboundary matrix B,
			//
			//		1.	perform the multiplication Bf (by performing the dot
			//			products B(k)•f, where B(k) is the kth row of B, in
			//			parallel) and check which entries of Bf are nonzero;
			//		2.	iterate over all cells and flip a density-p coin (i.e.
			//			a coin that shows "heads" with probability p) and exclude
			//			each cell for which the coin shows "tails." (For any cell
			//			already excluded, this does nothing; for any cell not yet
			//			excluded, this excludes it.)
			//
			// Passing `resources` as a fourth argument performs the underlying
			// matrix multiplication in parallel.

			vector<int>& exclude = this->exclude,
				include = this->include;

			arithmetic::NonzeroIndices<RingLike>(
				this->complex->Coboundary.Matrices[d],
				state.cochain,
				exclude,
				this->coefficients,
				resources
			);

			satisfied = N-exclude.size();

			// If we're debugging, verify that the cells corresponding to indices
			// reported here are actually not sent to 0.
			if (this->DEBUG) {
				for (auto& e : exclude) {
					typename RingLike::dtype r = arithmetic::SparseVectorDot<RingLike>(
						this->complex->Coboundary.Matrices[d][e],
						state.cochain,
						this->coefficients
					);
					assert(r > 0);
				}
			}

			// We then iterate over all cells and flip a density-p coin (i.e.
			// a coin that shows "heads" with probability p) and exclude each cell
			// for which the coin shows "tails." (For any cell already excluded,
			// this does nothing; for any cell not yet excluded, this excludes it.)
			vector<double>& probabilities = this->probabilities;

			// resources.random->template fill<std::mt19937,std::uniform_real_distribution<double>>(
			// 	this->RNG, this->unituniform, this->probabilities
			// );

			resources.random->template fill<std::mt19937,std::uniform_real_distribution<double>,double>(
				this->RNG, this->unituniform, this->probabilities
			);

			for (int i=0; i<N; i++) {
				if (this->probabilities[i] > p) exclude.push_back(i);
			}

			// Delete duplicates and get cells to include.
			arithmetic::helpers::deduplicate(exclude);
			arithmetic::helpers::diff(this->referenceIndices, exclude, include);

			// Sample from the kernel.
			SparseVector<RingLike> sample = arithmetic::SubmatrixKernelSample<RingLike>(
				this->complex->Coboundary.Matrices[d],	// complete dth coboundary matrix
				this->coefficients,						// ring
				include,								// rows to include
				this->intuniform,						// uniform random over field
				this->RNGs,								// RNG
				resources,								// compute resources
				this->DEBUG								// debugging
			);

			// If we're debugging, check whether we actually sampled from the kernel.
			if (this->DEBUG) {
				// Copy and pare down the coboundary matrix.
				int m = this->complex->Coboundary.Matrices[d].nrow,
					n = this->complex->Coboundary.Matrices[d].ncol;

				SparseMatrix<RingLike> subcbd(m,n);
				for (int& i : include) subcbd[i] = this->complex->Coboundary.Matrices[d][i];

				// Multiply, and check whether there's anything in the resulting std::vector;
				// there shouldn't be (i.e. it should have size 0).
				SparseVector<RingLike> outcome = arithmetic::SparseRightMultiplication<RingLike>(
					subcbd,
					sample,
					this->coefficients
				);
				assert(outcome.size() < 1);
			}

			//  Reassign the cochain.
			// state.cochain.reserve(sample.size(), false);
			// state.cochain.resize(sample.size());
			// // state.cochain.zero();

			// #pragma omp parallel for default(shared) if(resources.parallel->enabled)
			// for (int i=0; i<sample.size(); i++) {
			// 	// state.cochain.push_back(sample(i), sample[i]);
			// 	state.cochain(i) = sample(i);
			// 	state.cochain[i] = sample[i];
			// }

			// state.includes = included;
			state.cochain = sample;
			state.satisfied = satisfied;				// TODO satisfied of the previous cochain
			state.occupied = N-exclude.size();
			state.energy = -exclude.size();				// TODO energy of the previous cochain
			state.t = t;

			return state;
		}

		template <typename RingLike>
		SwendsenWang<RingLike>::State SwendsenWang<RingLike>::initialize(
			SwendsenWang<RingLike>::State& state
		) {
			size_t dimension = this->dimension-1;
			int N = this->complex->Cells[dimension];

			SparseVector<RingLike> cochain;
			for (int i=0; i < N; i++) cochain.push_back(
				(INDEX)i, (typename RingLike::dtype)this->intuniform(this->RNG)
			);

			cochain.compress();
			state.cochain = cochain;
			return state;
		}


		template <typename RingLike>
		SwendsenWang<RingLike>::State SwendsenWang<RingLike>::initialize(
			SparseVector<RingLike> c,
			SwendsenWang<RingLike>::State& state
		) {
			state.cochain = c;
			return state;
		}


		template <typename RingLike>
		SwendsenWang<RingLike>::SwendsenWang(
			complexes::Complex<RingLike>* complex,
			Ring* R,
			int dimension,
			bool DEBUG
		) : SwendsenWang<RingLike>(
			complex,
			R,
			dimension,
			statistics::selfdual,
			DEBUG
		) { };


		template <typename RingLike>
		SwendsenWang<RingLike>::SwendsenWang(
			complexes::Complex<RingLike>* complex,
			ModelParameters parameters
		) : SwendsenWang<RingLike>(
			complex,
			parameters.coefficients,
			parameters.dimension,
			parameters.temperatureFunction,
			parameters.DEBUG
		) { };

		
		template <typename RingLike>
		SwendsenWang<RingLike>::SwendsenWang(
			complexes::Complex<RingLike>* complex,
			Ring* R,
			int dimension,
			std::function<double(int)> temperatureFunction,
			bool DEBUG
		) : Model<RingLike,SparseVector>(R, dimension, DEBUG) {
			this->complex = complex;
			this->temperatureFunction = temperatureFunction;

			// Determine the field and build the boundary matrices for the Complex.
			this->complex->constructBoundaryMatrices(this->coefficients);

			// Default set of indices to compare against.
			std::vector<int> reference(this->complex->Cells[this->dimension]);
			std::iota(reference.begin(), reference.end(), 0);
			this->referenceIndices = reference;

			this->include = std::vector<int>();
			this->exclude = std::vector<int>();

			// Initialize a random number generator.
			std::random_device rd;
			this->RNG = std::mt19937(rd());

			// Initialize uniform distributions over the reals [0,1] and the
			// integers [0,...,q-1], where q is the characteristic of the
			// coefficient ring.
			this->unituniform = std::uniform_real_distribution<double>(0,1);
			this->intuniform = std::uniform_int_distribution<int>(
				0,
				this->coefficients->characteristic > 0 ? this->coefficients->characteristic-1 : 1
			);

			// Initialize one RNG per thread so (if necessary) we can sample
			// in parallel.
			this->RNGs = std::vector<std::mt19937>(omp_get_max_threads());
			for (int i=0; i<omp_get_max_threads(); i++) {
				std::random_device rrd;
				this->RNGs[i] = std::mt19937(rrd()+i);
			}

			// Empty vector for additional exclusion probabilities.
			this->probabilities = std::vector<double>(this->complex->Cells[this->dimension]);
		};
	}
}


#endif
