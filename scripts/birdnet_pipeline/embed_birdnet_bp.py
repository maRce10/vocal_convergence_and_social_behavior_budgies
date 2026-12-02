"""Setup before running this script (BirdNET embeddings, band-limited to 0.5-8 kHz).

Python environment: TensorFlow needs numpy below 2, so use a separate environment:
    python3 -m venv venv_tf
    ./venv_tf/bin/pip install "numpy<2" "tensorflow==2.15.1" pandas scipy
Model: clone BirdNET-Analyzer next to the project (or set BIRDNET_MODEL to the V2.4 FP32 .tflite).
Inputs: run export_calls.R first (writes calls_int16.bin and calls_meta2.csv to BIRDNET_WORK).
Run from the project root:  ./venv_tf/bin/python scripts/birdnet_pipeline/embed_birdnet_bp.py

The UMAP and PCA steps (pcs_bp.py, energy_birdnet_bp.py) need a separate environment with
numpy, pandas, scikit-learn, networkx and umap-learn (keep it apart from the TensorFlow one).

Original description:
BirdNET V2.4 embeddings with background-noise padding instead of zeros.

Each call in the extended selection table keeps 0.1 s of real background before and after
the selection (wave object = pre-margin + call + post-margin). For each call we:
  1. take the real pre/post margins and the call itself (resampled to 48 kHz);
  2. build a 2 s clip with the call centred and filled on both sides with background noise
     taken from the margins of other calls in the same recording (not a repeat of a single
     segment: random sub-chunks, random time reversal, random polarity and crossfades,
     level matched to the call's own background);
  3. pad the 2 s clip to BirdNET's 3 s input with the same kind of background fill;
  4. embed with the BirdNET V2.4 FP32 model (1024-d layer before the classifier).
"""
import os
import numpy as np
import pandas as pd
from scipy.signal import resample_poly
import tensorflow as tf
from scipy.signal import butter, sosfiltfilt
SOS = butter(5, [500, 8000], btype="bandpass", fs=48000, output="sos")  # same band as MFCC/spectral (0.5-8 kHz)

import os
WORK = os.environ.get("BIRDNET_WORK", "birdnet_work")  # intermediate files; relative to the project root
MODEL = os.environ.get("BIRDNET_MODEL", "BirdNET-Analyzer/birdnet_analyzer/checkpoints/V2.4/BirdNET_GLOBAL_6K_V2.4_Model_FP32.tflite")
SR = 48000
CLIP = 2 * SR        # 2 s clips
SIG_LEN = 3 * SR     # BirdNET input length
BATCH = 64
OUT = os.path.join(WORK, "birdnet_embeddings_bp.npy")
PARTIAL = os.path.join(WORK, "birdnet_embeddings_bp_partial.npy")
rng = np.random.default_rng(123)

meta = pd.read_csv(os.path.join(WORK, "calls_meta2.csv"))
raw = np.memmap(os.path.join(WORK, "calls_int16.bin"), dtype=np.int16, mode="r")
n = len(meta)
print("calls:", n, flush=True)


def to48(x, rate):
    if rate == SR:
        return x.astype(np.float32)
    g = np.gcd(SR, rate)
    return resample_poly(x, SR // g, rate // g).astype(np.float32)


# 1. real call + margins for every call, at 48 kHz
parts = []
for i in range(n):
    off, ln, rate = int(meta.offset[i]), int(meta.n_samples[i]), int(meta.samp_rate[i])
    x = to48(raw[off:off + ln].astype(np.float32) / 32768.0, rate)
    s = int(round(meta.start_s[i] * SR))
    e = int(round(meta.end_s[i] * SR))
    parts.append({"core": x[s:e], "pre": x[:s], "post": x[e:], "rec": meta.recording[i]})

# pool of real background margins per recording
pool = {}
for p in parts:
    pool.setdefault(p["rec"], []).append(p["pre"])
    pool[p["rec"]].append(p["post"])


def rms(x):
    return float(np.sqrt(np.mean(x ** 2)) + 1e-9)


def noise_fill(n_samples, segments, level):
    """Random background of length n_samples built from random sub-chunks of real margins."""
    out = np.zeros(n_samples, dtype=np.float32)
    pos = 0
    while pos < n_samples:
        seg = segments[rng.integers(len(segments))]
        if len(seg) < 64:
            continue
        L = int(rng.integers(int(0.02 * SR), int(0.1 * SR)))
        L = min(L, len(seg))
        a = int(rng.integers(0, len(seg) - L + 1))
        chunk = seg[a:a + L].copy()
        if rng.random() < 0.5:
            chunk = chunk[::-1]
        if rng.random() < 0.5:
            chunk = -chunk
        chunk = chunk * float(rng.uniform(0.8, 1.2))
        take = min(L, n_samples - pos)
        # short crossfade to avoid clicks
        f = min(int(0.005 * SR), take // 4)
        if f > 0 and pos > 0:
            ramp = np.linspace(0, 1, f, dtype=np.float32)
            chunk[:f] *= ramp
            out[pos:pos + f] *= (1 - ramp)
        out[pos:pos + take] += chunk[:take]
        pos += take
    return out * (level / (rms(out) + 1e-9))


def build_clip(p):
    core = p["core"]
    real = np.concatenate([p["pre"], p["post"]])
    level = rms(real) if len(real) else rms(core)
    segs = pool[p["rec"]]
    # 2 s clip: real margins adjacent to the call, background fill on both sides
    body = np.concatenate([p["pre"], core, p["post"]])
    fill = CLIP - len(body)
    left = fill // 2
    right = fill - left
    clip = np.concatenate([noise_fill(left, segs, level), body, noise_fill(right, segs, level)])
    # pad 2 s to 3 s with background fill (split across both sides)
    extra = SIG_LEN - len(clip)
    el = extra // 2
    er = extra - el
    return np.concatenate([noise_fill(el, segs, level), clip, noise_fill(er, segs, level)]).astype(np.float32)


# 2. BirdNET interpreter
tf.config.threads = None
it = tf.lite.Interpreter(model_path=MODEL, num_threads=os.cpu_count())
in_idx = it.get_input_details()[0]["index"]
out_idx = it.get_output_details()[0]["index"] - 1  # embedding layer
it.resize_tensor_input(in_idx, [BATCH, SIG_LEN])
it.allocate_tensors()

emb = np.zeros((n, 1024), dtype=np.float32)
done = np.zeros(n, dtype=bool)
if os.path.exists(PARTIAL):
    emb = np.load(PARTIAL)
    done = np.load(PARTIAL + ".done.npy")
    print("resuming, done:", done.sum(), flush=True)

todo = np.where(~done)[0]
for b in range(0, len(todo), BATCH):
    idx = todo[b:b + BATCH]
    batch = np.stack([sosfiltfilt(SOS, build_clip(parts[i])).astype(np.float32) for i in idx])
    if len(idx) < BATCH:
        batch = np.vstack([batch, np.zeros((BATCH - len(idx), SIG_LEN), dtype=np.float32)])
    it.set_tensor(in_idx, batch)
    it.invoke()
    emb[idx] = it.get_tensor(out_idx)[: len(idx)]
    done[idx] = True
    if (b // BATCH) % 50 == 0:
        np.save(PARTIAL, emb)
        np.save(PARTIAL + ".done.npy", done)
        print("done", int(done.sum()), "/", n, flush=True)

np.save(OUT, emb)
print("finished; embedding shape", emb.shape, flush=True)
