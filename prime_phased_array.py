"""
Number-theoretic antenna arrays: what happens to a beam when the antenna
positions follow primes, Fibonacci-like patterns, or randomness?

A linear phased array of N = 16 antennas sits on a line. Positions are in units
of half a wavelength (x = 1 means lambda/2). The far-field pattern is the
array factor

    AF(u) = (1/N) * | sum_n exp(j * pi * x_n * u) |,   u = cos(theta) in [-1, 1]

which is a Fourier transform of the positions. Structure in the positions
(spacing, parity, residues) shows up directly as structure in the beam.

For each geometry the script measures:
  - aperture (array length, in wavelengths)
  - null-to-null main-beam width (in u)
  - peak sidelobe level, PSL (dB): the loudest unwanted beam

Run:     python prime_phased_array.py
Output:  docs/prime_phased_array.html (interactive 3D + 2D, self-contained)
         array_metrics.csv       (the measured numbers)
Needs:   numpy, plotly
"""
import csv
import os
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

N = 16
STORY_MS = 3000   # time each layout stays on screen in the 'Parity story' animation
PHI = (1 + 5 ** 0.5) / 2


# ------------------------------------------------------------ geometries
def primes(count, skip_two=False):
    out, c = [], (3 if skip_two else 2)
    while len(out) < count:
        if all(c % p for p in range(2, int(c ** 0.5) + 1)):
            out.append(c)
        c += 1
    return np.array(out, dtype=float)


def balanced_primes_mod60(count):
    """Cycle through the 16 residues coprime to 60, taking the next prime in each."""
    residues = [1, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 49, 53, 59]
    pool = primes(500)
    buckets = {r: [p for p in pool if int(p) % 60 == r] for r in residues}
    chosen, i = [], 0
    while len(chosen) < count:
        r = residues[i % len(residues)]
        if buckets[r]:
            chosen.append(buckets[r].pop(0))
        i += 1
    return np.sort(np.array(chosen))


def fibonacci_chain(count):
    """Quasicrystal positions: floor(n * phi). Gaps of 1 and 2 follow the Fibonacci word."""
    return np.floor(np.arange(count) * PHI)


def random_sparse(count, lo, hi, seed=1):
    rng = np.random.default_rng(seed)
    inner = rng.choice(np.arange(lo + 1, hi), count - 2, replace=False)
    return np.sort(np.concatenate([[lo, hi], inner])).astype(float)


odd_primes = primes(N, skip_two=True)
GEOMETRIES = {
    "Uniform, λ/2 spacing (reference)": np.arange(N, dtype=float),
    "Uniform, λ spacing (too wide)": 2.0 * np.arange(N),
    "Primes 2, 3, 5, …": primes(N),
    "Odd primes 3, 5, 7, …": odd_primes,
    "Primes balanced mod 60": balanced_primes_mod60(N),
    "Parity-fixed odd primes (p+1)/2": (odd_primes + 1) / 2,
    "Fibonacci quasicrystal ⌊nφ⌋": fibonacci_chain(N),
    "Random sparse (same length as odd primes)": random_sparse(N, int(odd_primes[0]), int(odd_primes[-1])),
}


# ------------------------------------------------------------ physics
def array_factor(positions, u):
    x = positions - positions.mean()          # centre the array (no effect on |AF|)
    return np.abs(np.exp(1j * np.pi * np.outer(u, x)).sum(axis=1)) / len(x)


def metrics(positions):
    u = np.linspace(-1, 1, 400_001)
    af = array_factor(positions, u)
    c = len(u) // 2
    j = c
    while j + 1 < len(u) and af[j + 1] < af[j]:   # walk down the main lobe to its first null
        j += 1
    half = j - c
    side = np.concatenate([af[:c - half], af[j:]])
    psl = 20 * np.log10(max(side.max(), 1e-6))
    aperture = (positions.max() - positions.min()) / 2      # in wavelengths
    return dict(aperture=aperture, beamwidth=2 * u[j], psl=psl)


# ------------------------------------------------------------ figure
u_line = np.linspace(-1, 1, 4001)
theta_deg = np.degrees(np.arccos(u_line))
u_surf = np.linspace(-1, 1, 601)                 # sampled evenly in u so narrow lobes are resolved
phi = np.linspace(0, 2 * np.pi, 30)
U, PHI_GRID = np.meshgrid(u_surf, phi)
SIN = np.sqrt(1 - U ** 2)

fig = make_subplots(rows=1, cols=2, column_widths=[0.55, 0.45],
                    specs=[[{"type": "scene"}, {"type": "xy"}]], horizontal_spacing=0.1,
                    subplot_titles=("3D beam (array lies along the x axis)",
                                    "Gain vs angle (dB)"))
rows, names = [], list(GEOMETRIES)
for k, name in enumerate(names):
    pos = GEOMETRIES[name]
    m = metrics(pos)
    rows.append({"geometry": name, "positions (λ/2 units)": " ".join(f"{p:g}" for p in pos),
                 "aperture (λ)": round(m["aperture"], 1),
                 "null-to-null width (u)": round(m["beamwidth"], 3),
                 "peak sidelobe (dB)": round(m["psl"], 1) + 0.0})
    g = array_factor(pos, u_surf).reshape(1, -1).repeat(len(phi), axis=0)
    g_db = 20 * np.log10(np.maximum(g, 1e-3))
    R = np.maximum(g_db + 35, 0) / 35            # radius = dB above -35 dB floor: sidelobes stay visible
    f32 = lambda a: a.astype(np.float32)        # float32 keeps the HTML file small
    fig.add_trace(go.Surface(x=f32(R * U), y=f32(R * SIN * np.cos(PHI_GRID)), z=f32(R * SIN * np.sin(PHI_GRID)),
                             surfacecolor=f32(g_db), colorscale="Plasma", cmin=-35, cmax=0,
                             colorbar=dict(title="dB", x=0.5, len=0.75, thickness=14), visible=(k == 0),
                             hovertemplate="%{surfacecolor:.1f} dB<extra></extra>", showscale=True),
                  row=1, col=1)
    line_db = 20 * np.log10(np.maximum(array_factor(pos, u_line), 1e-3))
    fig.add_trace(go.Scatter(x=theta_deg.astype(np.float32), y=line_db.astype(np.float32), mode="lines", line=dict(color="#ffb703", width=1.5),
                             visible=(k == 0), showlegend=False,
                             hovertemplate="θ=%{x:.1f}°  %{y:.1f} dB<extra></extra>"),
                  row=1, col=2)


def title_for(r):
    return (f"<b>{r['geometry']}</b><br><sup>aperture {r['aperture (λ)']} λ  ·  "
            f"beam width {r['null-to-null width (u)']} (u)  ·  "
            f"peak sidelobe {r['peak sidelobe (dB)']} dB</sup>")


buttons = []
for k, r in enumerate(rows):
    vis = [False] * (2 * len(rows))
    vis[2 * k] = vis[2 * k + 1] = True
    buttons.append(dict(label=r["geometry"], method="update",
                        args=[{"visible": vis}, {"title.text": title_for(r)}]))

fig.add_hline(y=-13.3, line=dict(color="gray", dash="dot", width=1), row=1, col=2,
              annotation_text="uniform array sidelobe (−13 dB)", annotation_font_size=10)
fig.update_xaxes(title="angle from array axis θ (degrees)", range=[0, 180], row=1, col=2)
fig.update_yaxes(title="gain (dB)", range=[-35, 2], row=1, col=2)
box = dict(range=[-1.05, 1.05], showticklabels=False, title="", backgroundcolor="rgb(12,14,24)")
fig.update_layout(
    template="plotly_dark", height=640, margin=dict(l=10, r=10, t=110, b=10),
    title=dict(text=title_for(rows[0]), x=0.5),
    scene=dict(xaxis=box, yaxis=box, zaxis=box, aspectmode="cube",
               camera=dict(eye=dict(x=0.4, y=1.6, z=0.9))),
    updatemenus=[dict(buttons=buttons, direction="down", x=0.0, xanchor="left", y=1.18,
                      bgcolor="rgb(25,30,50)", font=dict(color="white", size=12)),
                 dict(type="buttons", showactive=False, x=0.0, xanchor="left", y=1.09,
                      bgcolor="rgb(25,30,50)", font=dict(color="white", size=12),
                      buttons=[dict(label="▶ Parity story", method="animate",
                                    args=[None, dict(frame=dict(duration=STORY_MS, redraw=True),
                                                     transition=dict(duration=0), fromcurrent=False)])])],
)

# "Parity story" animation: primes with 2 -> odd primes (ghost beam) -> parity fixed
STORY = ["Primes 2, 3, 5, …", "Odd primes 3, 5, 7, …", "Parity-fixed odd primes (p+1)/2"]
story_frames = []
for name in STORY:
    k = names.index(name)
    vis = [False] * (2 * len(rows))
    vis[2 * k] = vis[2 * k + 1] = True
    story_frames.append(go.Frame(name=name, data=[dict(type=("surface" if i % 2 == 0 else "scatter"), visible=v,
                                                        **({} if i % 2 == 0 else {"showlegend": False}))
                                                   for i, v in enumerate(vis)],
                                 traces=list(range(len(vis))),
                                 layout=dict(title=dict(text=title_for(rows[k])))))
fig.frames = story_frames

with open("array_metrics.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

print(f"{'geometry':45s} {'aperture λ':>10s} {'width u':>8s} {'PSL dB':>7s}")
for r in rows:
    print(f"{r['geometry']:45s} {r['aperture (λ)']:>10} {r['null-to-null width (u)']:>8} {r['peak sidelobe (dB)']:>7}")

os.makedirs("docs", exist_ok=True)
fig.write_html("docs/prime_phased_array.html", include_plotlyjs="cdn")  # loads Plotly from its CDN: much smaller file
print("Saved docs/prime_phased_array.html and array_metrics.csv")
fig.show()
