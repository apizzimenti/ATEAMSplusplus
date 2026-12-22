
remote ?= megltower
roptions = -rv --timeout=10 --ignore-existing --exclude-from=.config/.ignore

#########
## ENV ##
#########
SHELL := /bin/zsh
DIR := $(dir $(abspath $(firstword $(MAKEFILE_LIST))))
NPROCS := 1
OS := $(shell uname -s)

ifeq ($(OS),Linux)
	NPROCS := $(shell grep -c ^processor /proc/cpuinfo)
endif

ifeq ($(OS),Darwin)
	NPROCS := $(shell sysctl -n hw.ncpu)
endif

.ONESHELL:


push:
	@. ./.config/.$(remote); \
	rsync $(roptions) ./ $$REMOTEUSER@$$REMOTELOCATION:$$REMOTEROOT/ATEAMS++

pull:
	@. ./.config/.$(remote); \
	rsync $(roptions) "$$REMOTEUSER@$$REMOTELOCATION:$$REMOTEROOT/ATEAMS++/performance/profiling/models/*/data/" ./performance/profiling/models/*/data/

clean:
	rm -rf build logs

reset: clean
	sudo rm -rf /usr/local/include/phat /usr/local/include/SparseRREF /usr/local/include/ATEAMS++ /usr/local/include/ATEAMS++.h

build-noisy:
	@mkdir -p logs
	cmake -B build
	cmake --build build -v -- -j $(NPROCS)
	$(MAKE) logs


build:
	@mkdir -p logs
	cmake -B build
	cmake --build build -- -j $(NPROCS)
	$(MAKE) logs

logs:
	@sed -i.bak '/ATEAMS++/!d' ./logs/missed.log
	@sed -i.bak -E '/dependencies|cellar|Cellar|homebrew|usr|local|tests/d' ./logs/missed.log
	@awk '!seen[$$0]++' ./logs/missed.log > ./logs/missed.tmp.log
	@mv ./logs/missed.tmp.log ./logs/missed.log
	@rm ./logs/missed.log.bak


install:
	sudo cmake --install build

.PHONY: clean build logs

samples: FORCE
	screen -dmS profiling.timing.samples ./performance/performance.samples.sh


profile: FORCE
	rm -f performance/profiling.models.log
	screen -L -Logfile performance/profiling.models.log -dmS profiling.models ./performance/profiling/models/profiler.sh

time: FORCE
	rm -f performance/timing.persistence.log
	screen -L -Logfile performance/timing.persistence.log -dmS timing.persistence ./performance/timing.persistence.sh


test:
	@cd build; ctest

##########
## DOCS ##
##########
docs: FORCE
	@sed -e 's|`\$$|\\f$$|g' -e 's|$$`|\\f$$|g' README.md > README.friendly.md
	@doxygen
	@open file:///Users/apizzimenti/Dropbox/School/GMU/Research/Software/ATEAMS++/docs/index.html

FORCE: ;

