# Standalone Quasi-Continious Interpolation (QCI) code


### 07.12.2026
- Fix endless image add/remove loop
    - At most one image is added or removed per pass, so removal never uses an index shifted by an addition
    - `MINIMAGESEPARATION` must be less than half of `MAXIMAGESEPARATION` (checked at setup)
    - Safety cap on the number of add/remove passes per check
    - Images are added/removed on the accepted band, after the step
- Refresh energy and saved state (XPREV/GPREV/EPREV) whenever the band or the energy function changes
  (atom addition, image add/remove, failed steps, CHECKREP, spring constant / CONCUTABS changes);
  restart L-BFGS after image add/remove and failed steps (NDECREASE limit)
- Post-add minimisation stops early once the energy change drops below the new `MINADDETOL` (default 1.0D-3)

### 24.11.2026
- Various bug fixes
- Add angle potential (use: `K_BOND` <double>)

### 15.09.2026
- Implement new permutations modules
- Add harmonic bond potential which can be used for refining QCI interpolation reusl
    - Use:  `K_BOND` <double>

### 14.08.2026
- Change use from: ./QCI <natoms> <params_file> to ./QCI <params_file>
- Add NaN checks and check input files for correct format
- Add perm.allow generator script
### 23.07.2026.
- Full dihedrals now work
    - Parameter file setting: DIHEDRALS 2
- Added simple permutations for group size 3 (still in development)
- Fix for dynamic spring constant adjustment
- Documentation update
- Update testing dir with new Parameter file  

### 02.07.2026
- INTCONSTRAINTDEL & QCICONSTRREP keywords now obsolete and replaced with K_CONST and K_REP
- Spring aplied per atoms again

### 24.06.2026
- Image distance is not defined per (active) atom
- sensible valules seem to be: MIN image separation - 0.1, MAX image separation - 0.3

### 23.06.2026
- New key word: SPRING_GRAD_CONV Spring force convergence criterion (per atom)
- Spring force is now applied per image basis 


### 18.06.2026
- Initial setup for variable k_spring
- Improved output
- read from guess now works 


### New option to detect backbone crossings
 
 - DETECTBBCROSSINGS int_check_freq

### Note on linear groups - in development
 - Linear groups only work with AMBER atm!
 - Cannot be used together with frozen atoms or QCILINEAR
 - Add parameter option USELINGROUPS to enable


### New paramter options
- K_REP - strength of repulsion potenital (energy units)
- K_CONST - strength of constraint potential (energy units)

### Other important updates:
- Dihedral potential is quadratic and only applied to the chiral centres (DIHEDRALCONSTR).
- Repulsions are removed for any atoms that have a constraint between them (bond, angle, dihedral, etc. ) and for closest 4 atoms in the index sequence. 
- Constraints and repulsions equations were modified from the published ones, so the potential stregth unit is [energy]. Used to be [energy/distance^2].
