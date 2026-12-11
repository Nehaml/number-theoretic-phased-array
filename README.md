# 📡 Prime Antennas: what primes do to a radio beam (and the ghost beam they hide)

![Odd-prime array: a full-strength unwanted beam appears along the array axis](images/odd_primes_endfire_lobe.png)

**▶ Try it live:** [interactive 3D + 2D beam explorer](https://nehaml.github.io/number-theoretic-phased-array/prime_phased_array.html)

## The question

A phased array steers a radio beam using many small antennas in a row. The beam pattern is the **Fourier transform of the antenna positions**, so any structure in the positions shows up in the beam.

What happens if the antennas sit at **prime-numbered positions**, at **Fibonacci-like positions**, or at **random positions**?

## Setup

- 16 antennas on a line. Positions are in units of half a wavelength (λ/2), and all antennas are fed equally.
- Array factor: `AF(u) = |Σ exp(jπ·xₙ·u)| / N`, with `u = cos θ`.
- For each layout I measure:
  - **aperture**: array length, in wavelengths
  - **beam width**: null-to-null width of the main beam, in u
  - **peak sidelobe level (PSL)**: the strongest unwanted beam, in dB below the main beam (lower is better)

## Results

| Layout | Aperture (λ) | Beam width (u) | Peak sidelobe (dB) |
|---|---|---|---|
| Uniform, λ/2 spacing (reference) | 7.5 | 0.250 | −13.1 |
| Uniform, λ spacing (too wide) | 15.0 | 0.125 | 0.0 |
| Primes 2, 3, 5, … | 25.5 | 0.069 | −1.2 |
| Odd primes 3, 5, 7, … | 28.0 | 0.066 | 0.0 |
| Primes balanced mod 60 | 51.0 | 0.067 | 0.0 |
| **Parity-fixed odd primes (p+1)/2** | 14.0 | 0.132 | **−6.9** |
| Fibonacci quasicrystal ⌊nφ⌋ | 12.0 | 0.154 | −6.5 |
| Random sparse (same length as odd primes) | 28.0 | 0.058 | −6.8 |

(`array_metrics.csv` has the exact numbers and positions.)

## What I found

1. **Parity creates a ghost beam.** Every odd prime is an odd number. At `u = ±1` (along the array axis), each antenna contributes `exp(±jπ·odd) = −1`, so all 16 add up in phase. The result is a **second beam as strong as the main one** (0 dB). Including the prime 2 breaks the pattern only slightly (−1.2 dB).
2. **Balancing residues mod 60 does not fix it.** Spreading the primes evenly across residues mod 60 balances them mod 3 and mod 5, but they are all still odd, so the full-strength beam along the axis remains.
3. **Removing the parity does fix it.** Mapping p → (p+1)/2 mixes odd and even positions. The ghost beam disappears and the peak sidelobe drops to −6.9 dB.
4. **Primes are not magic.** Once the parity effect is removed, prime layouts behave like a random sparse array of similar length (−6.8 dB). The Fibonacci quasicrystal does about as well (−6.5 dB).

Takeaway: the arithmetic structure of the positions predicts exactly where unwanted beams will appear. Here it took a single fix, removing the shared parity, to make the prime layout usable.

![Parity-fixed primes](images/parity_fixed.png)

## Run it

```bash
pip install -r requirements.txt
python prime_phased_array.py
```

This opens the interactive figure (pick a layout from the dropdown), saves a self-contained HTML file to `docs/`, and writes `array_metrics.csv`. It also runs in Google Colab.

## Related work

Sparse arrays built from number theory are an active research area, for example **coprime arrays** (Vaidyanathan & Pal) and arrays based on difference sets. This project is a small, hands-on exploration of the same idea.

---
MIT License · Built by Neha Mishra
