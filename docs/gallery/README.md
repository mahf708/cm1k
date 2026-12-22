# Gallery

Pictures and films from cm1k runs, made for fun and for talks, after the giga-LES pictures of Khairoutdinov et al. (2009)
and Bogenschutz et al. (2025). The scripts are in `scripts/gallery/`. All of it was made on Perlmutter on 20 December 2026.

## The runs

| run | domain | grid | length | where |
|---|---|---|---|---|
| BOMEX, shallow trade-wind cumulus without rain | 12.8 km x 12.8 km x 3 km | 25 m everywhere, 512 x 512 x 120 | 6 h | 512 CPU ranks, 2 h |
| RICO, trade-wind cumulus with rain (Morrison, warm) | 51.2 km x 51.2 km x 4 km | 100 m by 40 m, 512 x 512 x 100 | 36 h | 512 CPU ranks, about 4 h |

Both use the default case namelists (`bomex.nml`, `rico.nml`) with a moving grid (`imove = 1`) that follows the clouds, and the new
2-d maps (`output_maps = 1`) every 20 s (BOMEX) or 60 s (RICO). The 3-d pictures come from short windows started from a restart
file, with 3-d snapshots every 6 s (BOMEX, from hour 4, 12 min) or 10 s (RICO, from hour 27, 20 min).

## What is here

| file | what it shows |
|---|---|
| `bomex_flight.gif`, `bomex_view.jpg` | A slow flight along the cloud field, 3-d. |
| `bomex_above.gif`, `bomex_above.jpg` | The whole BOMEX domain from above, hour 0 to 6. |
| `bomex_section.gif`, `bomex_section.mp4` | A vertical section through a growing cloud: vertical velocity, with the cloud drawn over it. |
| `bomex_evolution.png` | The life of the run: mean cloud water with height and time, and cloud cover. |
| `rico_rain.gif`, `rico_rain.mp4`, `rico_rain.jpg` | Rain shafts under the clouds at hour 27, seen from 200 m above the sea. |
| `rico_above.gif`, `rico_above.jpg` | The whole RICO domain from above, hour 1.5 to 36. |
| `rico_pair.gif`, `rico_pair.jpg` | Left: the clouds from above. Right: the air at the lowest level, heavier (blue) or lighter (red) than the mean, with rain overhead in grey. The cold pools under the raining clouds are the blue blobs. |
| `rico_winds.jpg` | Vertical velocity at 300 m, 1 km and 2 km. |
| `rico_evolution.png` | As for BOMEX, with the mean rain water as lines and the surface rain rate. |

The full-size films are too large for the repository. They are in `/pscratch/sd/m/mahf708/cm1port/viz/fig/`
(`rico_above.mp4` 56 MB, `rico_pair.mp4` 111 MB, `rico_winds.mp4` 60 MB, `bomex_above.mp4` 19 MB) and smaller copies in `fig/share/`.

## How the pictures are made, and what is not physics

- Cloud brightness from above is the two-stream albedo of the column cloud water path (droplet radius 12 µm, asymmetry 0.85). It
  is an estimate, not a radiative transfer calculation.
- Shadows from above are geometric: the cloud top and base heights, and a sun 38° above the horizon. They are not computed by the
  model's radiation.
- The 3-d views are drawn by a ray marcher (`clouds3d.py`): extinction from the cloud water, a sun ray through the cloud, an
  approximation for multiple scattering, a Henyey-Greenstein phase function, a sea surface with Fresnel reflection, and haze. The
  look is tuned by eye.
- Rain is drawn more opaque than it is (4 times in `rico_rain`), or it would hardly be seen.
- The 3-d films blend two snapshots, moved with the mean wind of the cloud layer, to make the frames between them (`--between`).
- The domain is periodic, so the 3-d views repeat it beyond its edges to fill the horizon.
- `rico_evolution.png` leaves out records of the profile file with impossible values (issue 40): 192 records of cloud cover
  and 24 of rain. They came from two copies of the restarted run writing the same profile file at once, a launch mistake
  of mine; since PR 42 cm1k_run refuses to start a second copy in the same directory. The maps and 3-d files are not affected.

## Making them again

The run scripts are in `/pscratch/sd/m/mahf708/cm1port/viz/q/` (`run.sh`, `window.sh`, `rico_films.sh`, ...). For example:

```
cm1k_run rico.nml --set nx=512 --set ny=512 --set dtl=5.0 --set imove=1 --set umove=-6.0 --set vmove=-3.8 \
  --set timax=129600 --set tapfrq=60 --set output_maps=1 --set map_z1=300 --set map_z2=1000 --set map_z3=2000 (3-d outputs off)
films.py runs/rico51/out fig/rico_pair pair --first 91 --every 2 --range 0.2 --workers 64 --title "..."
films.py runs/rico51/out fig/rico_above above --still 2161 --size 2048 --title "..."
evolution.py runs/rico51/out fig/rico_evolution.png "..." 3500
views.py runs/w3_rico51_24117/out fig/rico_rain --cam 9000 24000 200 --look 16000 33000 2600 --cam2 10500 26500 260 \
  --look2 16000 33000 2500 --fov 55 --sun 25 120 --rain-gain 4 --smooth 0.3 --between 2 --title "..." --part I/N
views.py ... --join      # with FFMPEG set to an ffmpeg that has libx264
```

The Python environment needs numpy, scipy, matplotlib, netCDF4, numba, pillow and an ffmpeg with libx264 (imageio-ffmpeg has one).

## BOMEX next to the 1969 photographs

| file | what it shows |
|---|---|
| `bomex_1969_pair.png` | B-57 plate 22 of 22 June 1969 (14:52 GMT, 13.1 N 56 W, from 15.8 km) and cm1k BOMEX at hour 4, straight down at the same scale. |
| `bomex_1969.png` | Four plates (21 to 24) and four cm1k hours in 12.5 km squares, with cloud sizes, distance to the nearest cloud and clustering. |

The photographs are from the NOAA "BOMEX Period III High-Level Cloud Photography Atlas" (1971,
https://repository.library.noaa.gov/view/noaa/26573), a US government work, page 62 of the PDF: the south leg of 22 June, inside
the BOMEX square, on one of the days behind the BOMEX case of Siebesma et al. (2003). `scripts/gallery/photos1969.py` says how a
panoramic plate is put on the ground and how clouds are counted. Two limits matter:

- The scale is 71 m per pixel at nadir, from how much consecutive plates overlap (61 s apart at 400 kt). Taking the scan as
  180 degrees between the dark bands at the ends of a plate instead gives 76 m. The scale is therefore known to about 7%.
- The printed plates are blurred to roughly 200 m. cm1k is smoothed the same way before its clouds are counted, so clouds
  smaller than about 250 m are not compared.

What it shows, for hours 3 to 6 of cm1k against plates 21 to 24:

- Cloud cover is 11% in cm1k (5 to 18% across thresholds) against 16% in the photographs.
- Median cloud size is 400 m against 440 m.
- cm1k has fewer clouds larger than 1 km: 2.3 per 100 km² against 5.6.
- cm1k has much less clear sea far from any cloud: 6% of it is more than 1 km from a cloud against 25%, and 0.3% more than 1.5 km against 13%.
- cm1k is less clustered: Iorg 0.33 against 0.43.

The domain size is not the reason. BOMEX on a 25.6 km domain (25 m, 6 h, m5451 job 63627840) gives the same numbers in 12.5 km
squares, and nearly the same in 20 km squares: 3.1 clouds larger than 1 km per 100 km², 5% of the clear sea more than 1 km from
a cloud, Iorg 0.35. Whatever makes the wide gaps and clusters of 22 June 1969 is missing from the BOMEX case itself.
`scripts/gallery/aster2006.py` makes the same comparison with the two 140 m ASTER cloud masks of Zhao and Di Girolamo (2006,
Figure 4). That figure is not in the repository because the masks are from a journal figure. It is in
`/pscratch/sd/m/mahf708/cm1port/viz/fig/trades_aster.png`.
