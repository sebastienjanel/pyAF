# Development notes

## pyAF
*****************************
Version 1: Michka Popoff, PhD work
→ Elasticity, stiffness tomography, adhesion, events, GUI, 3D, histogram stats

Version 2: Antoine Dujardin, PhD work
→ Elasticity fitting

Version 3: Javier Lopez-Alonso, PhD work
→ Migration to python3 and fitting algorithm
→ Export to r for data plotting

Version 4: Sébastien Janel and Nuno Duarte
→ Fixes for compatibilities with new libraries
→ Box plots
→ New fitting and BEC models

Version 5: Sébastien Janel
→ Updated python and libraries
→ Revamped interface (toggles, selectors, theme, autoscale, LUT, plotting)
→ Semi-automatic curve sorting
→ Additional elasticity models and improved fitting
→ Updated bottom effect correction factors (Garcia)
→ New Ting viscoelasticity fit (Garcia)
→ New microrheology (Alcaraz)
→ New breakthrough analysis
→ New brush model (Sokolov)
→ Dynamic force spectroscopy: Bell-Evans, Dudko-Hummer-Szabo, Friddle-Noy-De Yoreo
→ Events: bonds and tethers told apart, membrane tethers (Hochmuth, Brochard-Wyart)
→ New ROI window with ROI drawing assistance
→ New plant cells analysis: wall modulus and turgor pressure (Yamasaki, Beauzamy), cell geometry from the ROIs
→ JPK Smart Mapping files, single curves placed on the maps, leveling of the z motor steps
→ Complete new statistics: violin plots + superplots
→ Revamped result export with JSON
→ Nanosurf force maps (beta)
→ Projects saved as HDF5 with the settings in JSON (format 6, no pickle); projects of format 5 still opened (restricted reading)