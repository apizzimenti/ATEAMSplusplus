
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
	inline void deduplicate(std::vector<T>& v, int threshold=1e4) {
		// Sort (in parallel, if the vector's long enough).
		if (v.size() > threshold) std::sort(std::execution::par_unseq, v.begin(), v.end());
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
	 */
	template <typename T>
	inline void diff(std::vector<T>& A, std::vector<T>& B, std::vector<T>& r) {
		r.clear();

		std::set_difference(
			A.begin(), A.end(),
			B.begin(), B.end(),
			std::inserter(r, r.begin())
		);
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
	inline void diff(std::vector<T>& A, std::vector<T>& B, std::vector<T>& r, int size) {
		r.reserve(size);

		std::set_difference(
			A.begin(), A.end(),
			B.begin(), B.end(),
			std::back_inserter(r)
		);

		// r.erase(end, r.end());
	}
}

#endif
