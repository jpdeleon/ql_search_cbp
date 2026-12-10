# Where the nine covered TESS windows were lost

The [window audit](window_audit.csv) records seven windows without a matching blind trigger and two TOI-1338 triggers below the frozen S/N of 12. All nine are therefore lost by the S/N cut or earlier. The archives contain the emitted triggers. Determining why a trial failed before emission requires detector instrumentation.

TIC 172900988 had 19 and 13 samples in its two windows. Neither contained an eclipse-masked cadence. The ratios of the median residual flux inside the window to the median in the flanks imply depths of 6.64 and 1.63 ppt. The raw-aperture estimates were 2.39 and 3.25 ppt.

Run `uv run python benchmarks/tess_circumbinary/window_audit.py runs/exoplanet_eu_tess` after scoring. The script uses reference times only during this post-search audit. Flanks extend from half to 1.5 published durations on each side. The depth calculation uses finite flux measurements in each reduction and expresses the fractional drop from the flank median in ppt. Flank MAD measures local flux dispersion about the median and does not estimate correlated noise on a transit timescale. Downstream vetoes and manual review were never reached for these windows.
