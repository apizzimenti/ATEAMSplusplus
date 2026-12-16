
#ifndef ATEAMS_ARITHMETIC_HELPERS_H
#define ATEAMS_ARITHMETIC_HELPERS_H

#include <algorithm>
#include <execution>

#include "ATEAMS++/arithmetic/resources.h"

namespace ATEAMS::arithmetic::helpers {
	/**
	 * @brief Removes duplicates from a vector.
	 * @tparam T Type of data stored in the vector.
	 * 
	 * @param v Vector of type `T`.
	 * @param threshold If `v.size()` is larger than `threshold`, perform the
	 * 	deduplication in parallel; optional, default is \f$10^4\f$.
	 */
	template <typename T>
	static inline void deduplicate(std::vector<T>& v) {
		// Check whether this should be done in parallel or not.
		constexpr int TTRATIO = TASK_THREAD_RATIO;
		bool parallel = v.size() >= TASK_THREAD_RATIO*omp_get_max_threads();

		if (parallel) std::sort(std::execution::par_unseq, v.begin(), v.end());
		else std::sort(v.begin(), v.end());

		// Erase duplicates.
		v.erase(std::unique(v.begin(), v.end()), v.end());
	}


	/**
	 * @brief Performs the set difference \f$r = A-B\f$.
	 * @tparam T Type of data stored in each vector.
	 * 
	 * @param A Input.
	 * @param B Input.
	 * @param r Output.
	 * @param size Known size for r.
	 */
	template <typename T>
	static inline void diff(std::vector<T>& A, std::vector<T>& B, std::vector<T>& r, int size) {

		// Check whether this should be done in parallel or not.
		constexpr int TTRATIO = TASK_THREAD_RATIO;
		bool parallel = A.size() + B.size() >= TASK_THREAD_RATIO*omp_get_max_threads();

		if (parallel) {
			r.resize(size);
			auto end = std::set_difference(
				std::execution::par_unseq,
				A.begin(), A.end(),
				B.begin(), B.end(),
				r.begin()
			);
			r.erase(end, r.end());
		} else {
			r.clear();
			std::set_difference(
				A.begin(), A.end(),
				B.begin(), B.end(),
				std::inserter(r, r.begin())
			);
		}
	}

	
	/**
	 * @brief Performs the set difference \f$r = A-B\f$.
	 * @tparam T Type of data stored in each vector.
	 * 
	 * @param A Input.
	 * @param B Input.
	 * @param r Output.
	 */
	template <typename T>
	static inline void diff(std::vector<T>& A, std::vector<T>& B, std::vector<T>& r) {
		diff<T>(A, B, r, A.size());
			// r.resize(A.size());

			// // Check whether this should be done in parallel or not.
			// constexpr int TTRATIO = TASK_THREAD_RATIO;
			// bool parallel = A.size() + B.size() >= TASK_THREAD_RATIO*omp_get_max_threads();

			// if (parallel) {
			// 	auto end = std::set_difference(
			// 		std::execution::par_unseq,
			// 		A.begin(), A.end(),
			// 		B.begin(), B.end(),
			// 		r.begin()
			// 	);

			// 	r.erase(end, diff.end());
			// } else {
			// 	std::set_difference(
			// 		A.begin(), A.end(),
			// 		B.begin(), B.end(),
			// 		std::inserter(r, r.begin())
			// 	);
			// }
	}
}

#endif
