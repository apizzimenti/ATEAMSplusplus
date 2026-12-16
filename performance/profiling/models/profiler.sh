#!/bin/zsh

MODELS=("SwendsenWang")							# Models to test.
SCALE=16										# Lattice scale.
DIMENSION=4										# Lattice dimension.
TYPE=Cubical									# Lattice type.
FIELDS=(3)										# Finite field.
TRIALS=${1:-100}								# Number of trials; default to 100.

HOST=$(hostname -f)

export OMP_SCHEDULE="dynamic"
export OMP_WAIT_POLICY=PASSIVE

# Test persistence.
for MODEL in $MODELS; do
	for FIELD in $FIELDS; do
		if [[ $FIELD == 3 && "$MODEL" == "Bernoulli" ]]; then
			continue
		fi

		PADDEDSCALE=${(l(2)(0))SCALE}
		OUTDIR="./performance/profiling/models/$MODEL"
		PREFIX="profiler"

		STAT="$OUTDIR/data/$PREFIX.stat"
		RECORD="$OUTDIR/data/$PREFIX.record"
		IMG="$OUTDIR/data/$PREFIX.png"
		META="$OUTDIR/data/$PREFIX.metadata.json"

		# Refresh the profiling data.
		rm -f "$OUTDIR/data/*"
		mkdir -p "$OUTDIR/data"

		rn=$(date +%s)

		# Do a dry run, then record data..
		perf stat -d -o $STAT ./build/profiling.$MODEL $HOST $SCALE $DIMENSION $FIELD $TRIALS $rn $META
		# perf c2c record --call-graph fp -s -o $RECORD ./build/profiling.$MODEL $HOST $SCALE $DIMENSION $FIELD $TRIALS $rn $META
		perf c2c record -F 99 --call-graph dwarf,16384 -s -o $RECORD ./build/profiling.$MODEL $HOST $SCALE $DIMENSION $FIELD $TRIALS $rn $META
		
		perf script --input=$RECORD \
			| c++filt \
			| gprof2dot --format=perf --strip \
			| dot -Tpng -o $IMG > /dev/null

		echo "completed $PREFIX\n\n\n"
	done
done