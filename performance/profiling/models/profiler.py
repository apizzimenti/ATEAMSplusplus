
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import sys

from config import CONFIG

metadata = CONFIG.metadata
colors = CONFIG.colors
models = CONFIG.topics.models

for modelName in ["Bernoulli", "SwendsenWang", "InvadedCluster"]:
	MODEL = CONFIG.topics.models[modelName]
	data = MODEL.data("pangolin")

	for field in MODEL.parameters.fields:
		for dimension in MODEL.parameters.dimensions:
			metadata.initialize(plt)

			fig, ax = plt.subplots(**models.plots.defaults.subplots)
			bigs = np.empty(0)

			for branch, shortname in MODEL.branches.items():
				dat = data[branch]
				if dat.empty: continue

				sub = dat[(dat["field"] == field) & (dat["dimension"] == dimension)]
				bigs = sub["scale"] if len(sub["scale"]) > len(bigs) else bigs
				ax.plot(sub["scale"], sub["ttc"], label=shortname)

			if not len(bigs): continue

			ax.set_xscale("log", base=np.sqrt(2))
			ax.set_xlim(min(bigs)-1/2, max(bigs)+1/2)
			ax.set_xticks(bigs)
			ax.set_xticklabels([f"{int(t)}" for t in bigs])

			for i in bigs:
				ax.text(
					i, -0.075, #-0.075 if i%2 else -0.1,
					# rf"$(2^{{{int(np.log2(metadata.cells[dimension][xticks[i]]))}}})$",
					f"{metadata.halfcells[4][i]:,}",
					transform=ax.get_xaxis_transform(),
					ha="center",
					fontsize=4
				)


			ax.legend(loc="lower right", fontsize=6)

			CONFIG._defaults.yaxis.logTime(ax)

			plt.savefig(f"profiling/{modelName}.{dimension}.{field}.jpeg", dpi=1200, bbox_inches="tight")
			plt.clf()

