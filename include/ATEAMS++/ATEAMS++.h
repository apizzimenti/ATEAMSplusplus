
#ifndef ATEAMS_PUBLIC_H
#define ATEAMS_PUBLIC_H

#ifndef ATEAMS_DEFAULT_TASK_THREAD_RATIO
	#define ATEAMS_DEFAULT_TASK_THREAD_RATIO 4
#endif

#ifndef ATEAMS_DEFAULT_REDUCTION_METHOD
	#define ATEAMS_DEFAULT_REDUCTION_METHOD 1
#endif

#ifndef TASK_THREAD_RATIO
	#define TASK_THREAD_RATIO ATEAMS_DEFAULT_TASK_THREAD_RATIO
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

#define ATEAMS_VERSION "1.0.2"

#endif
