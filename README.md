# MRE-ROBK-Canadarm
## Overview
Main function:
* Imports necessary files
* Generates reachable poses from FK
* Generates continuous path from poses with splines
* Generates joint angles with matlab IK solver
  * Plot position error compared to reference poses
  * Plot joint angles over time
* Loads (and, if necessary, creates) Simulink model
* Solve again with Simulink IK
  * Plot position error compared to reference poses
  * Plot joint angles over time
* Added a function that solves the IK analytically
  * First joint is fixed to solve redundancy
  * Implemented checks for reachability
  * Script chooses the closest configuration
* Added a manually set operator at the start
  * switch manually between numerical and analytical IK
 
Additionally, the workspace script visualized the reachable area,
and the target_path script visualizes the main reference poses.

## Folder structure
* matlab: main matlab scripts described above
* results: produced plots and visualizations
* robot: meshes and urdf files, see [credits](#credits)
* simulink: contains the simulink model file and cache

## Results
Model work-space:
![Model work-space](results/workspace_pointcloud.png)

## Credits
The robot urdf model and mesh files were created by 1412kauti and accessed via:

`https://github.com/1412kauti/canadarm2_description/tree/ros2-jazzy`

based on:
`https://www.thingiverse.com/thing:5424067`

## Sources:
* https://www.asc-csa.gc.ca/eng/iss/canadarm2/data-sheet.asp
* https://space-robotics.org/robots/microgravity/canadarm2/
