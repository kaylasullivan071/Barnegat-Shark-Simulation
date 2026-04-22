Barnegat Bay Shark Biased Random Walk Simulation

The purpose of this repository is to simulate and analyze the movement patterns of virtual
sharks within the Barnegat Bay ecosystem using a Biased Random Walk model. This simulation 
builds off an existing fish telemetry package in RStudio (“positionR”). The updated simulation
integrates 2023 ROMS (Regional Ocean Modeling System) hydrodynamic data- specifically temperature,
salinity and velocity. The simulation models how specific physical oceanographic parameters
influence spatial behavior. The project validates these movements against a simulated array
of acoustic telemetry receivers which allows for an evaluation of detection efficiency and the
impact of environmental gradients on virtual shark movement.

The repository contains the R simulation script, data for Barnegat Bay and hydrophones,
and an environment file (renv.lock). The script loads the environment and hydrophone data,
calculates detection efficiency of the receivers, then sets ideal environmental conditions
and base steps for the biased random walk. The raster, virtual shark paths and receivers
are then plotted at the end to show results. The findings show that virtual  sharks hovered 
near their optimal conditions for parameters that were set to a higher sensitivity, which 
was expected. Furthermore, virtual hydrophones in the northern sections of Barnegat Bay 
logged higher detections, and the virtual sharks exhibited higher velocities during the 
nighttime hours.

Data access:
The high-resolution 15-day ROMS raster stacks required for this simulation:
https://drive.google.com/drive/folders/1qp2v3nriPngg1p4VD1tNhSStkmCvCWzD?usp=drive_link
Download the files from the link above and place them into the 'data' folder in this project's directory.


Citations:

Brownscombe, J.W. (2025). positionR: Tools for Analyzing Acoustic Telemetry Data -
	Positioning, Simulation, & Array Design. R package version 1.5.0.
	https://github.com/jakebrownscombe/positionR

Wilkin, J., Levin, J., Moore, A., Arango, H., López, A., & Hunter, E. (2022). 
  A data-assimilative model reanalysis of the U.S. Mid Atlantic Bight and Gulf of 
  Maine: Configuration and comparison to observations and global ocean models. 
  Progress in Oceanography, 209, 102919. https://doi.org/10.1016/j.pocean.2022.102919
