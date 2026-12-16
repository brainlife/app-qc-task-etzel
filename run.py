#!/usr/bin/env python3
"""Task fMRI QC on brainlife.io, following Etzel (2023).

Etzel JA (2023). Efficient evaluation of the Open QC task fMRI dataset.
Front. Neuroimaging 2:1070274.
Code: https://osf.io/ht543/ (openQC_fMRIQC.rnw and openQC_behav.rnw, R/knitr, Apache-2.0),
ported here to Python; plots follow the originals.

Inputs (from config.json):
  regressors  fMRIPrep confounds (neuro/regressors regressors.tsv): framewise_displacement,
              trans_x/y/z, rot_x/y/z
  events      events.tsv of the task run (neuro/func/task)
  bold        optional: preprocessed BOLD (neuro/func/task from fMRIPrep) for the mean, sd and
              tSNR images

Criteria (paper, Methods 2.3):
  A  frames with FD > 0.9 mm are censored; a run with 20% or more frames censored is omitted
  B  a participant with usable data for fewer than half of the trials is excluded
  C  no response to 5 or more trials in a row, or to more than 40% of trials, excludes
     (adapted from the HCP); expected trial counts per trial_type are checked when given
  D  the mean, sd and tSNR images are judged by eye
"""
import json
import math
import os
import shutil
import sys

import numpy as np

FD_THR = 0.9        # FD.thr in openQC_fMRIQC.rnw ("afni does >, not >=")
FD_PROP = 0.2       # FD.prop: omit the run if this proportion or more is censored
NORESP_RUN = 5      # openQC_behav.rnw: max(cts) >= 5
NORESP_PROP = 0.4   # length(inds)/nrow(ev.tbl) > 0.4

TSNR_COLOURS = None   # workbench ROY_BIG_BL positive half; built in tsnr_cmap()


def fail(message):
    print("ERROR: " + message, file=sys.stderr)
    sys.exit(1)


def read_tsv(path):
    lines = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    head, rows = lines[0], lines[1:]
    return {h: [r[i] if i < len(r) else "n/a" for r in rows] for i, h in enumerate(head)}


def num(values):
    out = []
    for v in values:
        try:
            out.append(float(v))
        except ValueError:
            out.append(float("nan"))
    return np.array(out)


def is_missing(v):
    return v in ("", "n/a", "NA", "nan", "NaN", "None")


def expected_counts(text):
    """'CONTROL:24,TASK:40' -> {'CONTROL': 24, 'TASK': 40}."""
    out = {}
    for part in (text or "").split(","):
        if ":" in part:
            k, v = part.split(":", 1)
            out[k.strip()] = int(v)
    return out


def tr_of(config, nvol_bold=None):
    if config.get("tr"):
        return float(config["tr"])
    for item in config.get("_inputs") or []:
        rt = (item.get("meta") or {}).get("RepetitionTime")
        if rt:
            return float(rt)
    if config.get("bold") and os.path.exists(config["bold"]):
        import nibabel as nib
        return float(nib.load(config["bold"]).header.get_zooms()[3])
    fail("no TR: set config 'tr', or give a BOLD input or RepetitionTime in its metadata")


def movement_figure(out, conf, ev, tr):
    import matplotlib.pyplot as plt
    n = len(conf["framewise_displacement"])
    fd = num(conf["framewise_displacement"])
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 4.3), sharex=True, gridspec_kw={"height_ratios": [1.2, 1]})
    colours = ["cyan", "blue", "#104E8B", "violet", "red", "darkred"]
    names = ["trans_x", "trans_y", "trans_z", "rot_x", "rot_y", "rot_z"]
    x = np.arange(1, n + 1)
    for i in range(1, 16):
        for ax in (ax1, ax2):
            ax.axvline(i * 60 / tr, color="darkgrey", lw=2)
    for y in (-3, -2, -1, 1, 2, 3):
        ax1.axhline(y, color="darkgrey", ls=":", lw=0.8)
    ax1.axhline(0, color="darkgrey", lw=0.8)
    for i in range(5, -1, -1):
        if names[i] in conf:
            vals = num(conf[names[i]])
            if i > 2:
                vals = np.degrees(vals)   # fMRIPrep rotations are radians
            ax1.plot(x, vals, color=colours[i], lw=0.9, label=names[i])
    if ev is not None:
        onsets = num(ev["onset"]) / tr
        ax1.plot(onsets, np.full(len(onsets), -2.4), "|", color="black")
    ax1.set_ylim(-2.5, 2.5)
    ax1.set_ylabel("trans. (mm) & rot. (degrees)", fontsize=8)
    ax1.legend(ncol=6, fontsize=7, loc="upper center", frameon=False)
    ax2.plot(x, fd, color="black", lw=0.9)
    ax2.axhline(FD_THR, color="red", lw=0.9)
    cens = np.where(fd > FD_THR)[0] + 1
    ax2.plot(cens, np.full(len(cens), -0.05), "x", color="red")
    prop = len(cens) / n
    ax2.text(0.02, 0.88, "%d volumes (%.2f) censored at FD>%s" % (len(cens), prop, FD_THR),
             transform=ax2.transAxes, color="red" if prop >= FD_PROP else "black", fontsize=9)
    ax2.set_ylim(-0.1, 1.3)
    ax2.set_xlim(1, n)
    ax2.set_ylabel("FD (mm)", fontsize=8)
    fig.tight_layout()
    fig.savefig(out, dpi=100)
    plt.close(fig)


def behaviour_figure(out, ev):
    """openQC_behav.rnw make.plot for one run."""
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(10, 1.8))
    types = sorted(set(ev["trial_type"]))
    palette = ["darkgreen", "goldenrod", "purple", "teal", "brown", "olive"]
    onset = num(ev["onset"])
    for k, t in enumerate(types):
        idx = [i for i, v in enumerate(ev["trial_type"]) if v == t]
        ax.plot(onset[idx], np.full(len(idx), 0.9), "|", color=palette[k % len(palette)], ms=14, label=t)
    if "response" in ev and "reaction_time" in ev:
        rt = num(ev["reaction_time"])
        responses = sorted({r for r in ev["response"] if not is_missing(r)})
        rcol = ["navy", "darkred", "darkorange", "grey"]
        for k, r in enumerate(responses):
            idx = [i for i, v in enumerate(ev["response"]) if v == r]
            ax.plot(onset[idx] + rt[idx], np.full(len(idx), 1.1), "|", color=rcol[k % len(rcol)], ms=14, label=r)
        if "accuracy" in ev:
            acc = num(ev["accuracy"])
            idx = [i for i, v in enumerate(ev["response"]) if not is_missing(v) and acc[i] == 1]
            ax.plot(onset[idx] + rt[idx], np.full(len(idx), 1.3), "v", color="black", ms=3)
    for i in range(10):
        ax.axvline(i * 60, color="grey", lw=0.6)
    ax.set_ylim(0.6, 1.5); ax.set_yticks([])
    ax.set_xlabel("time (seconds)")
    ax.legend(ncol=8, fontsize=7, loc="lower right", frameon=False)
    fig.tight_layout()
    fig.savefig(out, dpi=100)
    plt.close(fig)


def tsnr_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("roy", ["#000000", "#7f0000", "#ff0000", "#ff7f00", "#ffcc00", "#ffff00"])


def volume_figures(outdir, bold):
    """3dTstat -mean / -stdev and mean/sd, then the three middle planes as in do.three()."""
    import matplotlib.pyplot as plt
    import nibabel as nib
    img = nib.load(bold)
    data = img.get_fdata(dtype=np.float32)
    mean = data.mean(3)
    sd = data.std(3)
    with np.errstate(divide="ignore", invalid="ignore"):
        tsnr = np.where(sd > 0, mean / sd, 0)
    zooms = img.header.get_zooms()[:3]
    i, j, k = [s // 2 for s in mean.shape]
    stats = {}
    brain = mean > 0.3 * np.percentile(mean, 99)   # rough brain mask: works for raw and fMRIPrep (zero background) runs
    for name, vol, lim, cmap in (("mean", mean, (0, np.percentile(mean[brain], 99) if brain.any() else 1), "gray"),
                                 ("sd", sd, (0, np.percentile(sd[brain], 99) if brain.any() else 1), "gray"),
                                 ("tsnr", tsnr, (0, 150), tsnr_cmap())):
        fig, axes = plt.subplots(1, 3, figsize=(9, 3), facecolor="black")
        for ax, plane, aspect, label in ((axes[0], vol[i, :, :].T, zooms[2] / zooms[1], "i=%d" % i),
                                         (axes[1], vol[:, j, :].T, zooms[2] / zooms[0], "j=%d" % j),
                                         (axes[2], vol[:, :, k].T, zooms[1] / zooms[0], "k=%d" % k)):
            ax.imshow(np.clip(plane, *lim), cmap=cmap, vmin=lim[0], vmax=lim[1], origin="lower", aspect=aspect)
            ax.set_axis_off()
            ax.text(0.02, 0.95, "%s %s" % (name, label), color="lightblue", transform=ax.transAxes, fontsize=9, va="top")
        axes[0].text(0.02, 0.03, "colors: %.0f to %.0f" % lim, color="lightblue", transform=axes[0].transAxes, fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, "%s.png" % name), dpi=90, facecolor="black")
        plt.close(fig)
    stats["median_tsnr_in_brain"] = round(float(np.median(tsnr[brain])), 2) if brain.any() else None
    return stats


def usable_trials(ev, fd, tr):
    """Trials with no censored frame between onset and onset + duration (B)."""
    onset, dur = num(ev["onset"]), num(ev.get("duration", ["0"] * len(ev["onset"])))
    censored = fd > FD_THR
    ok = 0
    for o, d in zip(onset, dur):
        if math.isnan(o):
            continue
        d = 0 if math.isnan(d) else d
        first, last = int(o // tr), int((o + d) // tr)
        frames = censored[max(first, 0):min(last, len(fd) - 1) + 1]
        ok += int(not frames.any())
    return ok


PAGE = """<!doctype html><meta charset="utf-8"><title>Task fMRI QC</title>
<style>body{font:15px/1.5 system-ui,sans-serif;max-width:1000px;margin:24px auto;padding:0 16px}
img{max-width:100%%}td,th{border-bottom:1px solid #ddd;padding:3px 8px;text-align:left}
.include{color:#1a7f37}.exclude{color:#cf222e}</style>
<h1>Task fMRI quality control</h1>
<p>Protocol: Etzel (2023), <i>Efficient evaluation of the Open QC task fMRI dataset</i>. Automatic rating from
criteria A-C: <b class="%(rating)s">%(RATING)s</b></p>%(notes)s
<h2>Measures</h2><table>%(rows)s</table>
<h2>Movement</h2><p>Realignment parameters and FD from fMRIPrep. Grey lines are one-minute intervals; black ticks
are trial onsets. Red x marks volumes censored at FD &gt; %(fd)s. If %(prop)s or more of the frames are censored,
the run should not be included in analyses.</p><img src="movement.png">
<h2>Behaviour</h2><p>Trial onsets coloured by trial_type, responses at onset + reaction_time; triangles mark
accurate responses.</p>%(behav)s
<h2>Images (criterion D, judged by eye)</h2>%(images)s
"""

IMAGES = """<p><b>Temporal mean</b>: should resemble the template anatomy; more detail generally means higher quality.</p>
<img src="mean.png"><p><b>Temporal standard deviation</b>: blood vessels and the edge of the brain should be brightest,
and the brain shape clear.</p><img src="sd.png"><p><b>tSNR</b> (mean/sd): hotter is better; ideally grey matter would
be uniformly yellow.</p><img src="tsnr.png">"""


def main():
    import matplotlib
    matplotlib.use("Agg")
    config = json.load(open("config.json"))
    reg, events, bold = config.get("regressors"), config.get("events"), config.get("bold")
    if not reg or not os.path.exists(reg):
        fail("config 'regressors' (fMRIPrep confounds regressors.tsv) is missing")
    conf = read_tsv(reg)
    if "framewise_displacement" not in conf:
        fail("regressors.tsv has no framewise_displacement column (is it fMRIPrep's confounds file?)")
    ev = read_tsv(events) if events and os.path.exists(events) else None
    if ev is not None and "onset" not in ev:
        fail("events.tsv has no onset column")
    bold = bold if bold and os.path.exists(bold) else None
    tr = tr_of(config)

    out = os.path.join("report", "html")
    if os.path.exists("report"):
        shutil.rmtree("report")
    os.makedirs(out)

    fd = num(conf["framewise_displacement"])
    fd[np.isnan(fd)] = 0     # fMRIPrep leaves the first frame n/a
    n = len(fd)
    ncens = int((fd > FD_THR).sum())
    metrics = {"tr_s": tr, "num_volumes": n, "censored_volumes_fd_gt_0.9": ncens,
               "censored_proportion": round(ncens / n, 3), "mean_fd_mm": round(float(fd.mean()), 4),
               "max_fd_mm": round(float(fd.max()), 4)}
    exclude = []
    if ncens / n >= FD_PROP:
        exclude.append("A: %d of %d volumes (%.2f) censored at FD > %s; the run is omitted" % (ncens, n, ncens / n, FD_THR))

    if ev is not None:
        ntrials = len(ev["onset"])
        ok = usable_trials(ev, fd, tr)
        metrics.update({"trials": ntrials, "usable_trials": ok})
        if ncens / n >= FD_PROP:
            ok = 0     # an omitted run has no usable trials
        if ok < ntrials / 2:
            exclude.append("B: usable data for %d of %d trials (fewer than half)" % (ok, ntrials))
        if "response" in ev:
            miss = [is_missing(r) for r in ev["response"]]
            longest, cur = 0, 0
            for m in miss:
                cur = cur + 1 if m else 0
                longest = max(longest, cur)
            metrics.update({"no_response_trials": int(sum(miss)), "longest_no_response_run": longest})
            if sum(miss) / ntrials > NORESP_PROP:
                exclude.append("C: no response to %d of %d trials (> 40%%)" % (sum(miss), ntrials))
            if longest >= NORESP_RUN:
                exclude.append("C: %d no-response trials in a row (5 or more)" % longest)
            if "accuracy" in ev:
                acc = [float(a) for a, m in zip(ev["accuracy"], miss) if not m and not is_missing(a)]
                if acc:
                    metrics["accuracy_of_responded_trials"] = round(sum(acc) / len(acc), 3)
        counts = {t: ev["trial_type"].count(t) for t in sorted(set(ev.get("trial_type", [])))}
        metrics["trial_counts"] = counts
        for t, want in expected_counts(config.get("expected_trials")).items():
            if counts.get(t, 0) != want:
                exclude.append("C: %d %s trials, expected %d" % (counts.get(t, 0), t, want))
        behaviour_figure(os.path.join(out, "behaviour.png"), ev)
    movement_figure(os.path.join(out, "movement.png"), conf, ev, tr)
    if bold:
        metrics.update(volume_figures(out, bold))

    rating = "exclude" if exclude else "include"
    verdict = {"rating": rating, "exclude_reasons": exclude, "metrics": metrics,
               "rated_from": "criteria A-C; D (mean, sd and tSNR images) is judged by eye",
               "protocol": "Etzel 2023 (doi:10.3389/fnimg.2023.1070274)"}
    json.dump(verdict, open(os.path.join(out, "qc_verdict.json"), "w"), indent=1)
    notes = "".join('<p class="exclude">exclude: %s</p>' % r for r in exclude)
    if ev is None:
        notes += "<p>No events.tsv was given, so criteria B and C were not checked.</p>"
    rows = "".join("<tr><th>%s</th><td>%s</td></tr>" % kv for kv in metrics.items())
    open(os.path.join(out, "index.html"), "w").write(PAGE % {
        "rating": rating, "RATING": rating.upper(), "notes": notes, "rows": rows, "fd": FD_THR, "prop": FD_PROP,
        "behav": '<img src="behaviour.png">' if ev is not None else "<p>No events given.</p>",
        "images": IMAGES if bold else "<p>No preprocessed BOLD given, so there are no images to check.</p>"})
    open(os.path.join("report", "index.html"), "w").write(
        '<!doctype html><meta charset="utf-8"><meta http-equiv="refresh" content="0; url=html/index.html">'
        '<a href="html/index.html">Task fMRI QC report</a>\n')

    os.makedirs("regressors", exist_ok=True)
    with open(os.path.join("regressors", "regressors.tsv"), "w") as f:
        cols = list(conf)
        f.write("\t".join(cols + ["censor"]) + "\n")
        for r in range(n):
            f.write("\t".join([conf[c][r] for c in cols] + ["0" if fd[r] > FD_THR else "1"]) + "\n")
    json.dump({"censor": {"Description": "1 = volume kept, 0 = censored at FD > 0.9 mm (Etzel 2023)."}},
              open(os.path.join("regressors", "regressors.json"), "w"), indent=1)

    tags = ["qc-" + rating, "etzel-task-qc"]
    meta = {"qc": verdict}
    messages = [{"type": "success" if rating == "include" else "warning",
                 "msg": "Task QC rating: %s (image check D still to do)" % rating.upper()}]
    messages += [{"type": "warning", "msg": "exclude: " + r} for r in exclude]
    json.dump({"brainlife": messages, "report": {"tags": tags, "meta": meta},
               "regressors": {"tags": tags, "meta": meta}}, open("product.json", "w"), indent=1)
    print("++ rating: %s" % rating)


if __name__ == "__main__":
    main()
