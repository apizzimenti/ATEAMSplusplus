
#ifndef ATEAMS_PUBLIC_H
#define ATEAMS_PUBLIC_H

#ifndef ATEAMS_DEFAULT_TASK_THREAD_RATIO
	/**
	 * @brief ATEAMS-defined task/thread ratio: if there are more than four
	 * 	tasks per thread, the tasks are completed in parallel.
	 */
	#define ATEAMS_DEFAULT_TASK_THREAD_RATIO 4
#endif

#ifndef TASK_THREAD_RATIO
	/**
	 * @brief Sets a task/thread ratio recognizable by SparseRREF, just to give
	 * 	it some namespace independence.
	 */
	#define TASK_THREAD_RATIO ATEAMS_DEFAULT_TASK_THREAD_RATIO
#endif

#ifndef ATEAMS_DEFAULT_REDUCTION_METHOD
	/**
	 * @brief ATEAMS-specified default SparseRREF reduction method. Since we
	 * 	don't require any specific ordering/form of the kernel, this method
	 * 	picks the leftmost independent columns and calls it a day. (Over multiple
	 * 	rounds of testing, this is the fastest method).
	 */
	#define ATEAMS_DEFAULT_REDUCTION_METHOD 1
#endif

#ifndef DEFAULT_REDUCTION_METHOD
	/**
	 * @brief Sets a default reduction method reconizable by SparseRREF, just to
	 * 	give it some namespace independence.
	 */
	#define DEFAULT_REDUCTION_METHOD ATEAMS_DEFAULT_REDUCTION_METHOD
#endif

/**
 * @namespace ATEAMS
 * @brief Global namespace.
 */

#include "ATEAMS++/common.h"
#include "ATEAMS++/arithmetic/arithmetic.h"
#include "ATEAMS++/complexes/complexes.h"
#include "ATEAMS++/topology/topology.h"
#include "ATEAMS++/statistics/statistics.h"
#include "ATEAMS++/models/models.h"

/** @brief ATEAMS */
#define ATEAMS_VERSION "1.1.0"

#endif
