# ML_for_Nuclear_imaging_ToyModel
Repository for the ML toy model paper, "Machine-Learning for Nuclear Imaging with Coherent Vector Meson Production at the Electron-Ion Collider" 

The network is in the Python notebook `Diffractive_phi_ToyModel_finalv1.ipynb`. All figures and tables in the paper can be found here, as well as other diagnostic tests and evaluation checks. The notebook needs the csv files generated from the `FormFactor_writeCSV.cxx` script found in the **source** folder.

**source:** contains all of the header files needed to create the csv data file for the network. The `FormFactor_writeCSV.cxx` script generates the csv files. 

**csv_data_files:** contains the csv files for 3 different nuclear radii and an exponential that were generated from `FormFactor_writeCSV.cxx`. The csv files that are not gold are used for testing.

