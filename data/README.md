# Reference data

**fda_nozzle_re500/** - PIV measurements of the FDA benchmark nozzle at throat Re = 500, unmodified.
Source: https://github.com/OSEL-DAM/CFD-and-Blood-Damage-Benchmarks (`Nozzle/Data/SE_exp_0500.zip` and
`CD_Re_500.zip`), Hariharan and Malinauskas, FDA, doi:10.17917/C78G69. The repository states the work is in the
public domain. FDA does not endorse this project.

- Pressure blocks in some files are tagged `deleted-plot` by the authors, so pressure is not compared here.
- `PIV_conical_diffuser_500_468.txt` lists the stations and velocities of the *sudden expansion* orientation.
  It looks mislabelled and is left out of the conical comparison.

**ghia1982/u_centerline.txt** - Table I of Ghia, Ghia and Shin (1982), J. Comput. Phys. 48, 387-411, as
transcribed at https://gist.github.com/ivan-pi/3e9326d18a366ffe6a8e5bfda6353219. Only the Re = 100, 400 and 1000
columns are used. Two entries at higher Re look like typos (Re 3200 at y = 0.4531; Re 10000 at y = 0.5).
