
################################################################################
## Local build configuration based on user-supplied parameters.               ##
################################################################################

# Base compilation and linking options.
list(APPEND BASE_COMPILE_OPTIONS
	-march=native
	-flto
	-funroll-loops
	-fprefetch-loop-arrays
	-fno-rtti
)

if(LOG_MISSED_OPT)
	list(APPEND BASE_COMPILE_OPTIONS
		-fopt-info-missed=${PROJECT_SOURCE_DIR}/logs/missed.log
	)
endif()

if(NOEXCEPT)
	list(APPEND BASE_COMPILE_OPTIONS
		# -fno-exceptions
	)
endif()

# If we aren't debugging (which we should be...) then add NDEBUG to the list
# of compiler options.
if(NOT DEBUG)
	list(APPEND BASE_COMPILE_OPTIONS "-DNDEBUG")
endif()

# If we aren't profiling or debugging, we can omit frame pointers.
if(NOT DEBUGGER)
	if(TIMING)
		list(APPEND BASE_COMPILE_OPTIONS -Ofast -fomit-frame-pointer)

		set(TIMING_COMPILE_OPTIONS "${BASE_COMPILE_OPTIONS}")
		set(TIMING_LINK_OPTIONS "${BASE_COMPILE_OPTIONS}")
	endif()


	if(TEST)
		list(APPEND BASE_COMPILE_OPTIONS -Ofast -fomit-frame-pointer)

		set(TESTING_COMPILE_OPTIONS "${BASE_COMPILE_OPTIONS}")
	endif()


	if(PROFILE)
		list(APPEND BASE_COMPILE_OPTIONS -g -O2 -fno-omit-frame-pointer -fno-inline-functions-called-once -fno-optimize-sibling-calls)

		set(PROFILE_COMPILE_OPTIONS "${BASE_COMPILE_OPTIONS}")
		set(PROFILE_LINK_OPTIONS "${BASE_COMPILE_OPTIONS}")
	endif()
endif()


if(DEBUGGER)
	add_compile_options(
		-O1
		-g
	)
	add_link_options(
		-O1
		-g
	)
endif()
