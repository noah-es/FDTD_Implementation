# FDTD Computational Electromagnetism

A one-dimensional implementation of the finite-difference time-domain (FDTD) method in Python: a plane wave hits a lossy dielectric wall. Built for my BSc thesis in Physics at the University of Granada.

## What the animations show

**High frequency, f = 0.21**

![High frequency](Gif/high_frequency.gif)

**Low frequency, f = 0.04**

![Low frequency](Gif/low_frequency.gif)

A sinusoidal plane wave enters from the left edge (x = 0) and travels through vacuum until it reaches a wall between x = 80 and x = 100, with relative permittivity εr = 4 and conductivity σ = 0.04. The top panel shows the electric field E<sub>z</sub> and the bottom panel the magnetic field H<sub>y</sub>. The same three things happen at both frequencies:

- Part of the wave reflects at the wall. In front of it, the incident and reflected waves interfere, so the amplitude there is no longer constant.
- Inside the wall the wave travels at c/2, so its wavelength halves. The magnetic field becomes twice the electric field (H = nE in these units), and the conductivity drains energy from the wave.
- What comes out keeps travelling at c, with about 75% of the incident amplitude.

## Why about 75% gets through

Units: c = ε0 = μ0 = 1, so the wall's refractive index is n = √εr = 2.

In a single pass, the wave loses amplitude at each face of the wall and inside it:

| Step | Factor |
|---|---|
| Entering the wall, t = 2/(1+n) | 0.67 |
| Leaving the wall, t' = 2n/(1+n) | 1.33 |
| Losses over d = 20, e^(−αd) with α ≈ σ/(2n) = 0.01 | 0.82 |
| **Total** | **≈ 0.73** |

None of these factors depends on the frequency here. The wall is a low-loss dielectric (σ/ωε is 0.008 at f = 0.21 and 0.04 at f = 0.04), and in that regime the attenuation α does not change with frequency.

What does depend on frequency is the interference of the wave bouncing back and forth inside the wall (a Fabry-Pérot effect). Without losses, the transmitted amplitude would swing between 2n/(1+n²) = 0.8 and 1, depending on how many half-wavelengths fit in the wall. The simulation gives 0.76 at f = 0.21 and 0.74 at f = 0.04.

In the real world, Wi-Fi at 5 GHz goes through walls worse than at 2.4 GHz. That comes mostly from real building materials losing more at higher frequencies, and in good conductors from the skin depth δ = √(2/(ωμσ)) shrinking as the frequency rises. This model has a constant σ and stays in the low-loss regime, so it does not include that effect.

## Method

- Yee scheme in one dimension, with E<sub>z</sub> and H<sub>y</sub> staggered by half a cell in space and half a step in time.
- The grid is chosen from the frequency: at least 20 cells per wavelength inside the wall, where the wave is shortest, and a Courant number c·Δt/Δx of 0.5.
- The incident wave is injected at the left edge with a smooth three-period start.
- Both edges absorb whatever reaches them (first-order Mur boundaries), so the only reflections come from the wall.
- The lossy wall uses the standard update coefficients (1 − α)/(1 + α), with α = σΔt/(2ε).

## Run it

```bash
pip install numpy matplotlib pillow imageio imageio-ffmpeg

python fdtd_wall.py --f 0.21 --out Gif/high_frequency
python fdtd_wall.py --f 0.04 --out Gif/low_frequency
```

Each run writes a looping GIF, an MP4 and a still frame. Run `python fdtd_wall.py --help` for the other options.

## Author

- [@noah-es](https://github.com/noah-es)
