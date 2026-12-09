# SimEcoEvo
Coursework assignment for Scientific computing and simulation for ecology and evolution, of MSc CMEE modules at Imperial.

### Project Structure
```
SimEcoEvo/
├── README.md
├── .gitignore
├── HPC/
│   └── part1_hpc.pbs
├── code/
│   ├── Demographic.R
│   ├── parameters.R
│   ├── Part1_Local.R
│   ├── Part1_HPC.R
│   └── Part2_HPC.R
├── results/
│   ├── part1/
│   │   ├── part1_local.RData
│   │   ├── part1_local.pdf
│   │   └── hpc/
│   │       ├── part1_hpc_job_01.RData
│   │       ├── ...
│   │       └── part1_hpc_job_20.RData
│   └── part2/
└── logs/
    └── part1/
        └── ... (84 HPC log files)

```
### Development Diary
```Text
Nov 16 Browsed through the handout and tried to understand it. Started to set up github repository and linked it to vscode.
Nov 18 Built the structure for part 1 based on pseudocode.
Nov 19 Set up HPC intercept and tried to fill up part1_HPC code.
Nov 23 Completed part1 and test it on local device.
Nov 25 Improved code for HPC and collect data for figure b and save .e and .o log files and then sort the project structure in README.
Nov 26 Improved the panel graph and started part2.
Nov 27 Coded part2 and drew the graph to see if thing's going right.
Nov 28 Finished part2 and test with different parameters.
Nov 30 Adjusted Part1 panelb by adding error bar. Ajusted Part2 panel by changing the layout. Brainstormed essay strction for part3.
Dec 1 Picked Habitat Loss as topic and read relevant papers.
Dec 2 Thought about the setting of habitat and community.
Dec 4 Built code for clustered and random habitat in different levels of habitat loss and discussed how to make the species disperal and replacement rules resonable.
Dec 5 Built code for community based on part2 code.
Dec 6 Rethought about the model setting of part3, since the outcome looked weired.
Dec 8 Improve the habitat loss mechanism and community dynamics.
Dec 9 Just realised I should have been pushing my changes to GitHub as I went along, instead of saving everything for one big upload. Now I'm yelling while trying to push everything all at once. 😭
```

### Part 1: Stochastic Demographic Population Model
This is to utilize Stochastic Demographic Population Model to 

### Part 2: Neutral Model of An Ecological Community
This part is to characterise an ecological community from a neutral model simulation.
Open R and execute the original command: 
```bash 
R
source("code/Part2.R")
```
The outputs are stored in results/part2, which are:
```bash
Part2_plot.pdf
Part2.RData
```
#### Pseudocode
1. 

### Part 3: Spatial Neutral Model of an Ecological Community
Brief description of the ecological model and research question:
How to mange agricultural land to mitigate the influence of habitat loss on speceies richness? This research is to figure out a mode of agricultural land in biodiversity-concerned eco-land to balance the growing pressure of food and the protection of biodiversity like in subtropical area.

#### Model Structure
- Landscape: 20 × 20 subcommunities
- Individuals per subcommunity: 1,000
- Dispersal treatment: Same dispersal (SD)
- Dispersal parameter: λ = 0.8
- Dispersal kernel: Distance-dependent exponential kernel
- Boundary condition: Torus
- Dispersal window: 11 × 11

#### Habitat Loss Treatments
- Random habitat loss
- Clustered habitat loss
- Habitat loss levels: 0–95%

#### Simulation Design
- Number of replicates: 10
- Pristine simulation iterations: 1,000
- Post-loss simulation iterations: 1,000

#### HPC Implementation
Simulations were performed using Imperial College London's HPC
with PBS array jobs.

#### Reproducibility
Instructions for running the R scripts and PBS job submission：


#### Results
Description of output files and final figures:
Stored in result/part3 folder.
