# airFoil2D notes

## setup
- incompressibleFluid, SA, Spalding wall fn
- U = (25.75, 3.62) → 26 m/s, 8° AoA
- nuTilda freestream = 0.14 (high)
- chord ~35.05, span 0.05, c/4 at x = -8.787
- Re ~9e7 if nu = 1e-5 (check physicalProperties)

## baseline
- converged at 313 its
- Cl 0.971, Cd 0.0292, Cm 0.016
- Cl seems fine, Cd ~2-3x too high (expected ~0.01)
- dragDir rounded to 3 digits → ~0.6% off on Cd. use more digits: (0.99027 0.13921 0)

## y+
- min ~1160, max ~13300, avg ~8250
- way too high, wall fn way outside log law
- skin friction is basically whatever the wall fn says

## drag split (forcesIncompressible on t=313)
- pressure 84%, friction 16%
- friction Cd ~0.0046 → normal
- pressure Cd ~0.025 → this is the problem
- so freestream turbulence idea is mostly dead (only touches friction)

## separation check (wallShearStress X)
- attached = negative τx here
- only positive bit is at the nose = stagnation pt
- upper surface attached all the way to TE
- but y+ this high can hide separation, so not 100%

## what's left
- numerical diffusion? check fvSchemes
- far field too close?

## commands
```
foamPostProcess -solver incompressibleFluid -latestTime \
  -func "forcesIncompressible(patches=(walls), rhoInf=1, CofR=(-8.787 0 0), pitchAxis=(0 0 1))"

foamPostProcess -solver incompressibleFluid -func wallShearStress -latestTime
```

## gotchas
- can run function objects on saved time folders, no rerun needed
- -func looks in system/ first, else uses template w/ placeholders
- run paraFoam from case folder, not 313/
- paraview opens at t=0, go to last frame for new fields
- use narrow symmetric color range for sign, not magnitude

## next
- fvSchemes div(phi,U), div(phi,nuTilda)
- nuTilda run in separate folder, write prediction first (expect small Cd change)