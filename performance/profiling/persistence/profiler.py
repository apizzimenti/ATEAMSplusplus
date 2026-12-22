
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import sys

from config import CONFIG

metadata = CONFIG.metadata
colors = CONFIG.colors
models = CONFIG.topics.models
persistence = CONFIG.topics.persistence

data = persistence.perfdata("pangolin")

metadata.initialize(plt)

fig, ax = plt.subplots(**models.plots.defaults.subplots)
bigs = np.empty(0)

for dimension in persistence.parameters.dimensions:
	for branch, shortname in persistence.branches.items():
		dat = data[branch]
		if dat.empty: continue

		for variant in persistence.parameters.variants:
			sub = dat[(dat["variant"] == variant) & (dat["dimension"] == dimension)]
			if not len(sub): continue
			
			bigs = sub["scale"] if len(sub["scale"]) > len(bigs) else bigs
			ax.plot(sub["scale"], sub["ttc"], label=f"{shortname}.{variant}")

	if len(bigs) < 1: continue

	ax.set_xscale("log", base=np.sqrt(2))
	ax.set_xlim(min(bigs)-1/2, max(bigs)+1/2)
	ax.set_xticks(bigs)
	ax.set_xticklabels([f"{int(t)}" for t in bigs])

	for i in bigs:
		try:
			ax.text(
				i, -0.075 if i%2 else -0.1,
				# rf"$(2^{{{int(np.log2(metadata.cells[dimension][xticks[i]]))}}})$",
				f"{metadata.cells[dimension][i]:,}",
				transform=ax.get_xaxis_transform(),
				ha="center",
				fontsize=4
			)
		except: pass


	ax.legend(loc="lower right", fontsize=6)

	CONFIG._defaults.yaxis.logTime(ax)

	plt.savefig(f"profiling/persistence.{dimension}.jpeg", dpi=1200, bbox_inches="tight")
	plt.clf()

