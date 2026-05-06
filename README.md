# erraqabi2016pliable: Pliable Rejection Sampling

Code accompanying the paper:

> Akram Erraqabi, Michal Valko, Alexandra Carpentier, Odalric-Ambrym Maillard.
> **Pliable Rejection Sampling.**
> In *Proceedings of the 33rd International Conference on Machine Learning (ICML 2016)*.
> [arXiv:2604.22385](https://arxiv.org/abs/2604.22385)

This is a research-time release of the original experimental code from 2015–2016, archived for reproducibility. It is provided as-is and not actively maintained.

## Layout

```
matlab/        MATLAB implementation of PRS + experiment scripts
matlab/data/   Saved .mat result files (clutter / scale / peakiness experiments)
notebook/      PRS_clutter.ipynb — Python experiments notebook
comparison/    Python comparison scripts (PRS vs A* Sampling baseline)
```

## Dependencies

**MATLAB experiments (`matlab/`):**
- MATLAB R2014 or newer
- No external toolboxes required for the core scripts; plotting uses included `shadedErrorBar.m`

**Python notebook + comparison scripts:**
- Python 2.7 (the original; later Python may need minor edits)
- numpy, scipy, matplotlib, scikit-learn, pandas
- Jupyter (for the notebook)
- The **A\* Sampling** library by Maddison, Tarlow, Minka (NIPS 2014), used as a baseline for `PRS_vs_Astar.py` and `PRS_clutter.py`. Get it from the authors' release; place `astar.py` (and supporting modules) on your `PYTHONPATH`. We do not redistribute that code here.

## Reproducing the paper experiments

### Figure: PRS rate vs sample size (clutter problem, MATLAB)

```matlab
cd matlab
PRS_clutter_scale       % runs the clutter scaling experiment
plot_fixed_n            % regenerates figures from saved .mat data
```

### Figure: dimension scaling (MATLAB)

```matlab
cd matlab
PRS_dim_scale
```

### Figure: peakiness scaling (MATLAB)

```matlab
cd matlab
PRS_peakiness_scale
plot_peakiness
```

### Python comparison vs A\*

```bash
cd comparison
python PRS_vs_Astar.py     # 1D experiments
python PRS_clutter.py      # clutter problem in d=2
python clutter_2.py        # alternative clutter setup
```

The Python notebook `notebook/PRS_clutter.ipynb` reproduces a subset of the comparison figures interactively.

## Citation

```bibtex
@inproceedings{erraqabi2016pliable,
  author    = {Akram Erraqabi and Michal Valko and Alexandra Carpentier and Odalric-Ambrym Maillard},
  title     = {Pliable Rejection Sampling},
  booktitle = {Proceedings of the 33rd International Conference on Machine Learning},
  series    = {ICML 2016},
  year      = {2016},
}
```

## Authorship

**Code** in this repository was written by **Akram Erraqabi**.

**Paper authors** (all contributed to the research):

- Akram Erraqabi
- Michal Valko (https://misovalko.github.io)
- Alexandra Carpentier
- Odalric-Ambrym Maillard

## Archival notes

This is a verbatim release of the experimental code as it stood in 2015–2016, with only minimal cosmetic cleanup (one-line header comments, one removed debug variable, a portable `inkscape` invocation in `consvg.sh`). Specifically, we did **not**:

- port the Python scripts from Python 2 to Python 3 (you will see `print` statements, `from __future__ import division`, and the deprecated `sklearn.neighbors.kde` import);
- refactor or modernize the MATLAB scripts;
- rerun the experiments to regenerate the saved `.mat` outputs in `matlab/data/`.

If you want to reproduce a result and the Python 2 environment is awkward, the MATLAB scripts are usually the more direct path. Please file an issue if something is missing or doesn't run.

## License

MIT, copyright Akram Erraqabi — see [LICENSE](LICENSE).
