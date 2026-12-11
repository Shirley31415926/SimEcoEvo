# SimEcoEvo
**Scientific Computing and Simulation for Ecology and Evolution**
MSc Computational Methods in Ecology and Evolution (CMEE), Imperial College London

This repository contains the simulation code, analysis scripts and reproducibility files for the Scientific Computing and Simulation for Ecology and Evolution coursework. The project is organised into three parts, progressing from stochastic population dynamics to neutral community assembly and a spatially explicit model of habitat loss.

All R scripts are designed to be run from the root directory of the repository: SimEcoEvo/.

### Part 1: Stochastic Demographic Population Model
The first part compares deterministic and stochastic versions of a stage-structured demographic model. All initial individuals are adults. Population trajectories are simulated locally for initial populations of 10 and 100 adults, while extinction probabilities are estimated for initial population sizes of 3, 10, 30 and 100 adults.

High-throughput computing (HPC) is used to run independent stochastic simulations. 20 PBS array jobs are submitted, with 40 simulations per initial population size in each job. This produces 800 simulations for each population size and 3,200 simulations in total.

**Main outputs**
- `results/part1/Part1_HPC_plot.pdf` — final two-panel figure.
- `results/part1/Part1_HPC_summary.RData` — processed HPC results and extinction summaries.
- `results/part1/Part1_extinction_summary.csv` — extinction probabilities and confidence intervals.
- `results/part1/part1_local.RData` — local population trajectories.
- `results/part1/hpc/` — individual HPC result files, if retained

### Part 2: Neutral Model of An Ecological Community
The second part implements a stochastic neutral community model. A community is represented by a vector of integer species identities. At each neutral replacement event, one individual is selected to die and is replaced by the offspring of another individual. The dead individual cannot reproduce in that event. The offspring either establishes a new species with probability \(ν\), or inherits the species identity of its parent.

One generation consists of \(J\) neutral replacement events. The model compares two contrasting initial conditions: maximum initial richness, in which every individual belongs to a different species, and minimum initial richness, in which all individuals belong to the same species.


Species abundance distributions are converted into octave classes and averaged over the post-burn-in period (generations 101–200), rather than being calculated from a single final community.

Execute the original command to run the script: 
```bash 
Rscript code/Part2.R
```
**Main outputs**
- `results/part2/Part2_Plots.pdf` — final two-panel figure.
- `results/part2/Part2.RData` — simulation results and average octave distributions.

### Part 3: Spatial Neutral Model of an Ecological Community
The third part extends the neutral community model by introducing spatial structure and habitat removal.

**Research question**
Effect of different spatial configuration (random-like versus clustered) and habitat loss on immediate and subsequent landscape-scale species richness under a fixed dispersal regime

The model is motivated by the challenge of retaining biodiversity in landscapes subject to increasing land-use pressure. It focuses on how habitat configuration influences species richness, rather than directly modelling agricultural production or identifying an optimal land-management strategy.

#### Model Structure
| Component | Parameter or mechanism |
|---|---|
| Landscape | 20 × 20 toroidal grid |
| Number of subcommunities | 400 |
| Initial individuals per cell | 1,000 |
| Initial species pool | 1,000 species |
| Dispersal treatment | Same dispersal (SD) |
| Dispersal parameter | λ = 0.8 |
| Dispersal kernel | w(d)=exp(- 0.8d) |
| Dispersal neighbourhood | 11 × 11 cells |
| Boundary condition | Toroidal |
| Community dynamics | Neutral reproduction and random replacement |

Each individual produces one offspring per generation. Offspring are assigned dispersal destinations using distance-dependent weights, and replace randomly selected residents in active cells. Community size therefore remains fixed within every remaining habitat cell.

#### Habitat Loss Treatments
- Random habitat loss: destroyed cells are selected sequentially using distance-weighted sampling, producing a less spatially concentrated pattern
- Clustered habitat loss: the selection weights favour cells close to those already destroyed, producing more spatially concentrated habitat removal
- Habitat loss levels: 0–95%

#### Simulation Design
- Number of replicates: 10
- Pristine simulation iterations: 1,000
- Post-loss simulation iterations: 1,000

**Main outputs**
- `results/part3/hpc/part3_sd_rep_[](01-10).rds` — replicate-level simulation data.
- `results/part3/hpc/part3_sd_rep_[](01-10).csv` — replicate-level summary data.
- `results/part3/all_replicates.csv` — combined replicate results.
- `results/part3/spp_richness_summary.csv` — summary statistics for plotting.
- `results/part3/Part3_Plot.pdf` — final multi-panel figure.

The pristine burn-in diagnostic is implemented separately in `Part3_burnin.R`. The production experiment in `Part3.R` uses a fixed 1,000-generation pristine run; it does not automatically use a stability-selected endpoint from the separate diagnostic.

## Requirements
- R and `Rscript`.
- The `Rcpp` package for the spatial individual-based model in Part 3.
- Access to Imperial College London's research computing service for the HPC simulations.
- A working PBS environment for submitting and monitoring array jobs.

On the Imperial HPC system, load the R module specified in the relevant PBS script. Ensure that `Rcpp` is installed and available in the R environment used for Part 3.

## Running the simulations
All commands below should be executed from the root of `SimEcoEvo/`.

### Part 1 — Local simulation and HPC
First, run the local simulations to generate test population trajectories and check that the demographic model works correctly before submitting jobs to the HPC cluster:
```bash
Rscript code/Part1_Local.R
```

Submit 20-job PBS array for extinction simulations:
```bash
qsub HPC/part1_hpc.pbs
```

Check the job status using cluster's job-monitoring commands. Once all jobs have completed, generate the final figure and summary data:
```bash
Rscript code/Part1_plot.R
```

The plotting script reads local simulation data and 20 HPC result files, checks the completeness of the simulations, and calculates extinction probabilities for the four initial population sizes.

### Part 2 — Neutral community simulation
Run the complete simulation and plotting pipeline locally:
```bash
Rscript code/Part2.R
```

The script saves the simulation results and the final PDF figure in `results/part2/`. No HPC submission is required for this part.

### Part 3 — Spatial habitat-loss experiment
Submit the Part 3 PBS array after checking that the array indices match the replicate numbers in `Part3.R`:
```bash
qsub HPC/part3_hpc.pbs
```

After all replicate jobs have completed, combine the replicate-level output and generate the final summary figure:
```bash
Rscript code/Part3_summary.R
```

The separate pristine burn-in diagnostic can be run using:
```bash
Rscript code/Part3_burnin.R
```
This diagnostic assesses whether landscape richness has reached an operational quasi-stable plateau. It is separate from the fixed-duration pristine run used in the current production experiment.

## Testing and validation
The scripts include parameter checks and validation of simulation outputs.
Examples of checks:
- **Part 1:** the plotting script checks that all 20 HPC result files are present, that 3,200 simulations have been collected, that each initial population size has 800 simulations, and that simulation seeds are unique.
- **Part 2:** input parameters are checked for valid values, including community size, simulation duration and speciation probability. The abundance octave calculation is checked against the community's species abundances.
- **Part 3:** the community update functions validate landscape dimensions, habitat values, active cells and species identities before updating the community.

Stochastic simulations are assessed using reproducibility and model invariants rather than expecting every run to produce identical trajectories. Fixed random seeds should reproduce the same run, while independent seeds should generate distinct stochastic realisations

#### HPC and computational records
The Part 1 PBS array uses 20 jobs. Each job runs 40 stochastic simulations for each of the four initial population sizes. Unique seeds are assigned to individual simulations to ensure independent, reproducible random streams.

For Part 3, each replicate is assigned to a PBS array task. The task runs both spatial configurations across all habitat-loss levels.

The `HPC/` directory contains the PBS submission scripts. The `logs/` directory retains representative standard-output (`.o`) and error (`.e`) files as evidence of HPC execution. Three sample `.o` files and three sample `.e` files should be retained for each HPC run, as required by the coursework handout.

## Reproducibility and data management
- Run all scripts from the repository root so that relative file paths resolve correctly.
- Use the random seeds recorded in the scripts or output files to reproduce stochastic simulations.
- Keep the compact RDA/RDS files or summary data required to regenerate the final figures.
- Avoid committing large intermediate files. If an RDA file exceeds 10 MB, exclude it from Git and provide sufficient summary data to reproduce the final analysis stage.
- Keep the PBS scripts and representative HPC log files in the repository.
- Record the R and package versions used for the final simulations.

## Model References
de Jager, M. and Pos, E.T. (2026) ‘Variation in species’ dispersal capacities amplifies effects of habitat loss and fragmentation on biodiversity loss’, *Ecosphere*, 17(1), e70516. https://doi.org/10.1002/ecs2.70516

### Project Structure
```
SimEcoEvo/
├── README.md
├── .gitignore
│
├── HPC/
│   ├── part1_hpc.pbs
│   └── part3_hpc.pbs         
│
├── code/
│   ├── Demographic.R
│   ├── parameters.R
│   ├── Part1_Local.R
│   ├── Part1_HPC.R
│   ├── Part1_plot.R
│   ├── Part2.R
│   ├── Community.R
│   ├── Habitat.R
│   ├── Part3.R
│   ├── Part3_burnin.R
│   └── Part3_summary.R
├── logs/
│   ├── part1/
│   │   ├── [sample .e files] #(84 HPC log files)
│   │   └── [sample .o files]
│   └── part3/
│       ├── [sample .e files]
│       └── [sample .o files] #(Here .e and .o files are combined)
└── results/  
    ├── Assignment_HabitatLoss.pdf                
    ├── part1/
    ├── part2/
    └── part3/

```
The `results/` directory is created by the scripts. Only the files inside `code/` and `logs/` needed to reproduce the final analysis and figures should be retained in the repository.


### Development Diary
*Note: 
The diary was updated locally in VS Code throughout the coursework.
However, I initially misunderstood the requirement to push each update to GitHub. 
The repository was first pushed on 9 December 2026, so the earlier entries were not included in the GitHub commit history, which is really disappointing. 
```Text
2026 Nov 16 Browsed through the coursework handout and tried to understand what was required for each part. Started setting up the GitHub repository and linked it to VS Code. I decided to organise the project into separate folders for code, results and HPC scripts so that it would be easier to manage later.

Nov 18 Built the structure for Part 1 based on pseudocode. I separated the deterministic and stochastic simulations and started thinking about how to store the population trajectories for plotting. I expected the deterministic model to give a smooth trajectory, while the stochastic model should show more variation, especially with a smaller initial population. Planned to get the local simulation working first.

Nov 19 Set up the HPC environment and started filling in the `Part1_HPC.R` code. The main challenge was organising the simulations so that each array job could run independently. I also worked on assigning different random seeds to avoid repeating the same stochastic simulations. Used AI occasionally to clarify the PBS array structure and checked the suggested code against the coursework instructions.

Nov 23 Completed the first version of Part 1 and tested it on my local machine. Generated population trajectories for initial populations of 10 and 100 adults. The results showed more noticeable fluctuations in the smaller population, which was what I expected. I also checked that the population trajectories and output dimensions were correct before moving on to HPC.

Nov 25 Improved the HPC code and collected the results for Figure 1b. Completed the 20 cluster jobs, with 40 simulations for each initial population size per job. Saved the `.e` and `.o` log files and started organising the project structure and README. I expected extinction probability to decrease with initial population size, and the simulation results generally followed this pattern. Used AI for some help with checking the HPC workflow and organising the results, but verified the number of simulations and random seeds in my own code.

Nov 26 Improved the Part 1 graph, especially the layout and readability of the two panels, and started Part 2. I began writing the neutral model using a community vector to represent species identities. The plan was to build the model using small functions, starting with one neutral replacement event before running the full simulation.

Nov 27 Coded the main part of Part 2 and generated an initial graph to see if the results were going in the right direction. I compared maximum initial richness, where every individual was a different species, with minimum initial richness, where all individuals belonged to one species. I expected the two communities to become more similar over time because of neutral replacement and speciation. I also worked on calculating species abundance octaves. Used AI occasionally to discuss the replacement logic and octave calculation, then checked them against the definitions in the handout.

Nov 28 Finished the first version of Part 2 and tested it with different parameter values. Checked whether the model could handle changes in community size, simulation duration and speciation rate. The two initial conditions showed different patterns at the beginning, but their richness became more similar later. I also made sure that the abundance distribution was averaged after burn-in rather than taken from only the final generation. This helped me understand that dynamic equilibrium does not mean that species richness stays exactly constant.

Nov 30 Adjusted the Part 1 Panel B by adding error bars and improved the layout of the Part 2 figure. Started brainstorming the essay structure for Part 3. I considered several possible topics and became interested in habitat loss because it could extend the neutral model by adding spatial structure. I planned to compare random and clustered habitat loss while keeping the dispersal setting fixed, so that the effect of spatial configuration could be examined more clearly. Used AI to discuss possible research questions, but kept the model relatively simple.

Dec 1 Picked habitat loss as the topic for Part 3 and started reading relevant papers. I became particularly interested in the debate about whether habitat configuration has an independent effect on species richness, or whether habitat amount is more important. Planned to use landscape-scale species richness as the main response variable and compare immediate changes with those occurring after further community dynamics.

Dec 2 Thought more about the landscape and community settings. Decided on a 20 × 20 grid with 1,000 individuals per subcommunity and a fixed dispersal parameter of 0.8. I expected increasing habitat loss to reduce landscape richness, but I was less certain about whether clustered or random loss would have the stronger effect. This became the main comparison in my research question. Used AI as a small help to discuss the biological rationale and whether the proposed model was feasible within the coursework time.

Dec 4 Built the code for random-like and clustered habitat loss at different levels of habitat removal. I also discussed how to make the dispersal and replacement rules reasonable. I decided to use distance-dependent dispersal and random replacement to extend the neutral model from Part 2. My prediction was that habitat loss would reduce immediate richness, while spatial configuration could influence how much richness was retained during subsequent community dynamics. The next step was to connect the habitat and community functions and test them together.

Dec 5 Built the spatial community code based on the Part 2 model. The main change was moving from one community vector to multiple subcommunities arranged on a grid. I added dispersal between active cells and used a toroidal boundary to avoid edge effects. I expected the landscape to maintain the same number of individuals within each remaining cell after replacement. Used AI occasionally to help think through the spatial update process and possible coding issues, then checked the implementation using the model's population-size constraints.

Dec 6 Rethought the model settings for Part 3 because the initial results looked weird. I was not sure whether the problem came from the habitat-loss mechanism, the community dynamics or the number of iterations. Instead of immediately interpreting the graph, I decided to look again at the simulation process and initial conditions. I also realised that species richness could continue to decline through neutral drift even without additional habitat removal. This made me reconsider how to interpret the difference between immediate and later richness.

Dec 8 Improved the habitat-loss mechanism and community dynamics. I changed the experimental workflow so that the same pristine community endpoint was copied into the different habitat-loss treatments within each replicate. 
This should make the comparison between random-like and clustered loss fairer. I kept the dispersal parameter fixed and used 10 replicates. The production run still used 1,000 pristine and 1,000 post-loss iterations. I expected this paired design to reduce variation caused by different starting communities.

Dec 9 Just realised I should have been pushing my changes to GitHub as I went along, instead of saving everything for one big upload. Now I'm yelling while trying to push everything all at once. 😭 
I managed to get the repository uploaded and started checking the project structure. This made me realise that version control is part of the development process, not something to leave until the end. From now on, I will push code and diary updates more regularly. Used AI to understand the Git status and merge messages, but checked the changes before committing.

Dec 10 Generated the second plot: extinction debt and ran the brunin script. 
I found out the 1000 was not enought for the community to reach stability, so I changed it to 10000 time steps. I quickly modify the README.md file according to the handout requirements.
After that I kept writing the essay and let the computer run the burin script. Not sure if I have enough time to rerun the part3 script after burnin, so I put the original chart in it just in case.
I find out that my diary doesn't meet the requirement as well (yelling 😭, why do I put the mark scheme the last part to read after all the things have been done). I check the browser records and AI chat records to rethink of what I did, then add enough information of diary to meet the requirements (It's absolutely not like a real diary, but I don't know another way to make it right). 
Pristine burn-in finally reached the predefined quasi-stability criterion at generation 12,200. Landscape richness decreased from 1,000 to 127 species before reaching the selected baseline.
This changed my earlier assumption that the model could not reach stability within the available simulation period.
Upload the assignment pdf with original plots given the time limitation. Will rerun the model which reach stabilization in HPC later.

Dec 11 Final submit the README and run the 13000 iteration hpc but the results are not added since the interesting fingding is similar to the original one.
```