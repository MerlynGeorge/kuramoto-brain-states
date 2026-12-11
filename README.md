# Kuramoto synchrony in C/MPI: six coupling conditions and a community network

CSCI 596: Scientific Computing and Visualization (Fall 2026)  
Student: Merlyn George

This project simulates the Kuramoto model of coupled phase oscillators with a parallel C/MPI program. It looks at how coupling strength shapes collective synchrony, as a loose qualitative visualization.

[Page with just the animations](animations.md)

![Six coupling conditions, same oscillators and starting phases](all_to_all/results/anim_conditions.gif)

*Animation: the same 1000 oscillators (same natural frequencies, same starting phases) at six coupling strengths. Each dot is one oscillator's phase on the unit circle, and the arrow shows the order parameter r (length) and the mean phase (direction). `all_to_all/results/anim_conditions.gif`*

## 1. Overall

| |                                                                                                                                                                                                                                                                                                                                                                                                                                              |
|---|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| **Problem** | How does collective synchrony of coupled oscillators depend on coupling strength? What happens when the oscillators are grouped into communities that are strongly coupled inside and weakly coupled to each other?                                                                                                                                                                                                                          |
| **Model** | Kuramoto model with Gaussian natural frequencies; coupling measured relative to the critical coupling K_c                                                                                                                                                                                                                                                                                                                                    |
| **Methods** | Forward-Euler time stepping; C with MPI; three programs (all-to-all, ring, community network); validation against theory, a serial program, and an independent numpy implementation; scaling runs on the USC CARC cluster (Discovery)                                                                                                                                                                                                        |
| **Main results** | The simulated order parameter follows the large-N theory curve. The fluctuations of r peak near K_c. The same seed gives different final mean phases (symmetry breaking). In the community network, whether the communities line up with each other depends on the strength and number of links between them. Also, some seeds end in a stable "twisted" state. The community program reaches about 15 times speedup on 16 ranks (one node). |
| **Scope** | A model study, not an analysis of brain data (see Section 2)                                                                                                                                                                                                                                                                                                                                                                                 |

## 2. Scope: what this project does and does not claim

The model itself has no anatomy, no neurons, and no frequency bands. Each oscillator is a single phase. Three of the six conditions below are chosen as **loose, qualitative analogues of patterns reported in the literature** for waking, psychedelic, and meditative states. The other three are **reference points on the coupling axis** (the incoherent limit, the critical point, and the hypersynchronous limit). The reference points are properties of the model. These are not claims about any brain state. Nothing here is fitted to, or compared with, recordings from a brain.

The meditation label carries an asterisk because the evidence is mixed. Gamma-band synchrony has been reported in long-term meditators (Lutz et al., 2004), while two recent MEG studies find differences between meditation styles in complexity and in a criticality-related measure, and not one common pattern (D'Andrea et al., 2024; Pascarella et al., 2025). The seizure-like label likewise names a limit of the model (nearly all oscillators locked together); how seizures relate to synchrony is itself a debated question.

Kuramoto-type models are used in brain-network research, for example on empirical connectomes and in large simulation platforms (Breakspear et al., 2010; Gómez-Gardeñes et al., 2010; Villegas et al., 2014; Schmidt et al., 2015; Woodman et al., 2014). This project is a much simpler, teaching-scale version of that idea.

A fuller discussion is in [DISCUSSION.md](DISCUSSION.md).

## 3. The model

For N oscillators with phases θᵢ and natural frequencies ωᵢ (Gaussian, mean 0, standard deviation σ):

```
dθᵢ/dt = ωᵢ + (K/N) Σⱼ sin(θⱼ − θᵢ)
```

The collective state is summarized by the order parameter

```
r e^{iψ} = (1/N) Σⱼ e^{iθⱼ}
```

where r (between 0 and 1) measures how synchronized the population is. ψ is its mean phase. Using this, the equation for one oscillator becomes

```
dθᵢ/dt = ωᵢ + K r sin(ψ − θᵢ)
```

so every oscillator feels the others only through the single pair (r, ψ). This is why one time step costs O(N) and not O(N²) (Strogatz, 2000, Eqs. 3.1 to 3.3; Acebrón et al., 2005).

**Critical coupling.** For a symmetric, single-peaked frequency distribution g(ω), synchrony appears at K_c = 2 / (π g(0)) (Strogatz, 2000, Section 4). For a Gaussian, g(0) = 1/(σ√(2π)), so

```
K_c = σ √(8/π) ≈ 1.596 σ
```

The Gaussian value is a specialization of Strogatz's general formula, worked out for this project. All coupling strengths below are stated as K/K_c with σ = 1.

**Finite size.** For a finite number of oscillators, r below K_c is not exactly zero but a small jitter of size about N^(−1/2) (Strogatz, 2000, Sections 3.3 and 5.1). The transition is rounded; for a Gaussian distribution, the scaling of r at K_c is N^(−1/5) (Tang, 2011). This is why the simulated r at K/K_c = 1.0 in the table below is not zero.

### The six conditions

N = 1000, σ = 1, Δt = 0.05, run to t = 60. "Measured r" is the average over the second half of the run (mean ± standard deviation in time). "Theory r" is the large-N value from the self-consistency equation (Strogatz, 2000, Eq. 4.5), solved numerically.

| Condition | K/K_c | Measured r | Theory r | Role |
|---|---|---|---|---|
| Incoherent limit | 0.5 | 0.040 ± 0.019 | 0 | Reference point |
| Critical point | 1.0 | 0.230 ± 0.051 | 0 | Reference point |
| Near-critical (psychedelic-motivated) | 1.15 | 0.547 ± 0.016 | 0.598 | Loose analogue |
| Moderate synchrony (waking-motivated) | 1.5 | 0.830 ± 0.006 | 0.850 | Loose analogue |
| High synchrony (meditation-motivated\*) | 2.5 | 0.960 | 0.964 | Loose analogue |
| Hypersynchronous limit (seizure-like) | 5.0 | 0.991 | 0.992 | Reference point |

\*Evidence for this label is mixed; see Section 2. The motivation for the other two analogue labels comes from the entropic-brain and criticality literature (Carhart-Harris et al., 2014; Carhart-Harris, 2018; Cocchi et al., 2017; O'Byrne & Jerbi, 2022), including critical commentary (Papo, 2016) and a whole-brain modelling study of psychedelic-related entropy (Herzog et al., 2023). The K/K_c values are illustrative choices, not fitted.

The fluctuation of r in time is largest at K/K_c = 1.0 (0.051, against 0.019 at 0.5 and 0.016 at 1.15), as expected near the critical point at finite N.

## 4. Methods

### Numerical method
Forward Euler with Δt = 0.05. A check with a smaller time step changed the measured r by about 0.001 (0.8302 against 0.8310 at K/K_c = 1.5), small next to the seed-to-seed spread (about 0.014 at N = 1000, K/K_c = 1.5). Initial phases are uniform on [0, 2π) and natural frequencies are Gaussian, drawn from the Lehmer random-number generator used in the course molecular dynamics codes (Nakano, 2026).

### Three programs

| Program | What it does | Parallel pattern |
|---|---|---|
| `kuramoto.c` | Serial all-to-all baseline, O(N) per step; can write phase snapshots for the animation | none |
| `kuramoto_mpi.c` | All-to-all, oscillators split into blocks over MPI ranks | One `MPI_Allreduce` of two sums (Σcos θ, Σsin θ) per step gives r and ψ on every rank. Jump-ahead of the random-number generator makes the initial state independent of the number of ranks. |
| `kuramoto_ring.c` | Each oscillator coupled to k neighbors on each side (weight K/(2k+1)) | Halo exchange of neighbor phases with point-to-point messages: `MPI_Irecv` posted first, then `MPI_Send`, then `MPI_Waitall`; optional overlap of interior computation with the messages |
| `kuramoto_comm.c` | 16 communities on a ring of communities; all-to-all inside each community with strength K_in, sparse links between neighboring communities | Each rank owns whole communities, so sums inside a community need no communication. Only the phases of the NLink linked oscillators cross rank boundaries (halo exchange as in the ring program). |

**Community model in equations.** For oscillator i in community c:

```
dθᵢ/dt = ωᵢ + K_in r_c sin(ψ_c − θᵢ)                         (inside the community)
       + K_out [ sin(θ_L − θᵢ) + sin(θ_R − θᵢ) ]             (only if i is one of the NLink linked oscillators)
```

where (r_c, ψ_c) is the order parameter of community c, and L and R are the oscillators in the same position inside the two neighboring communities. The wiring between communities is made up for this project; the communities are loose stand-ins for brain areas. Two quantities describe the result: the mean of the communities' own r_c (how synchronized each community is by itself) and R_comm, the length of the average of exp(iψ_c) over the communities (how well the communities line up with each other; about 0.22 when 16 phases are random, 1 when they are all equal).

### Validation
1. **Theory:** The time-averaged r from a sweep over K/K_c (18 values, 5 seeds each, N = 1000) follows the large-N theory curve and shows the fluctuation peak near K_c (`all_to_all/results/fig_r_vs_K.png`).
2. **Serial against MPI:** The MPI program gives results identical to the serial program, tested on 1 to 7 ranks and on Discovery.
3. **Ring:** With N = 2k + 1 every oscillator is coupled to every other one, and the ring program must reproduce the all-to-all program; results must not depend on the number of ranks. Both tests passed on Discovery (job 14295857, log in `ring/ring_14295857.out`).
4. **Community program** (`community/results/comm_14315924.out`): results are bit-for-bit identical on 1, 2, 4, 8, and 16 ranks, with computation-communication overlap on and off. An independent numpy implementation (`community/ref_comm.py`) agrees with the C program to the five printed decimals for the community order parameters at every report, in three setups (random start, seeded start, no coupling between communities). Setting NLink = 0 gives the same result as K_out = 0.

## 5. Results

### 5.1 Synchronization transition and fluctuations
![r versus K/Kc](all_to_all/results/fig_r_vs_K.png)

### 5.2 The six conditions
![r(t) for six conditions](all_to_all/results/fig_r_vs_time.png)

The phase histograms below show the phases relative to the mean phase at the end of each run. The Shannon entropy H of the histogram (24 bins, maximum 4.58 bits) falls from 4.56 bits in the incoherent run to 1.31 bits in the hypersynchronous run. This is the entropy of the phase distribution, a descriptive number, and is not a thermodynamic entropy.

![Phase histograms](all_to_all/results/fig_phase_hist.png)

### 5.3 Spontaneous symmetry breaking
The equation is unchanged if every phase is shifted by the same angle, yet above K_c the oscillators lock around one direction, chosen by the random starting phases. Across 60 seeds at K/K_c = 1.5 (N = 1000), r is about the same every time (0.849 ± 0.014, close to the theory value 0.850) while the final mean phase ψ is spread over the whole circle (length of the mean of exp(iψ) is 0.07; about 0.11 is typical for 60 random angles).

![Symmetry breaking](all_to_all/results/fig_symmetry_breaking.png)

### 5.4 Community network
N = 1600 in 16 communities (100 oscillators each), K_in/K_c = 1.5, 50 linked oscillators per community, one seed, and only K_out changes between the four runs. Each community synchronizes by itself quickly (mean r_c about 0.84 to 0.93 in all four runs). Whether the communities line up with each other depends on K_out:

| K_out/K_c | R_comm (second half of the run) | What happens |
|---|---|---|
| 0 | 0.23 | No links; community phases are unrelated (about the value for random phases) |
| 0.5 | 0.54 | Partial alignment, still slowly changing at t = 80 |
| 1 | 0.32 | A stable twisted state: the community phases are locked but wind once around the ring (winding number −1), so R_comm is low although every community is internally synchronized |
| 2 | 0.97 | Aligned within t ≈ 20 |

![Community network, final state](community/results/fig_network_final.png)

![Community network animation](community/results/anim_network.gif)

*Each circle is a community. Color and line direction show its mean phase, and line length shows how synchronized it is by itself. A rainbow around the ring is a twisted state.*

A sweep over the number of linked oscillators (1 to 100) and K_out (0 to 8 times K_c), with 3 seeds per cell (`community/comm_data/sweep.txt`, 126 runs), shows alignment rising with both, and a large seed-to-seed spread in some cells, meaning that different seeds end in different states. I inspected the twisted state in the run above and in a few other cells. I did not inspect every cell with a large spread. The strongest coupling tested (8 times K_c) aligns the communities less well than moderate coupling.

![Alignment heatmap](community/results/fig_comm_heatmap.png)

![Alignment over time](community/results/fig_comm_R_vs_time.png)

### 5.5 Scaling on Discovery
**Community program** (N = 1.6 million, 100 time steps, 3 repeats, one node, `community/comm_data/scaling.txt`):

| Ranks | Speedup | Efficiency | Communication share of run time |
|---|---|---|---|
| 2 | 1.99 | 1.00 | 0.1% |
| 4 | 3.99 | 1.00 | 0.1% |
| 8 | 7.78 | 0.97 | 2.1% |
| 16 | 14.9 (best run 15.8) | 0.93 | 5.9% |

The speedup is close to ideal because each step is dominated by computation and only the small halo is communicated. One of the three 16-rank runs was slower than the other two (communication share 15% against about 1%). This was most likely caused by other users' jobs running on the cluster at the same time. Communication time is measured on rank 0 and includes waiting for neighbor ranks. This is a single-node, shared-memory measurement, so it says little about communication between nodes.

![Community scaling](community/results/fig_comm_scaling.png)

**All-to-all program**: Strong and weak scaling were measured. See `all_to_all/results/scaling_plot.png` and the raw log `all_to_all/results/scale_13716387.out`. In the weak-scaling measurement the efficiency declined from about 0.95 to 0.86 over the tested range of ranks.

## 6. Repository layout

```
README.md      this full write-up, with works cited
animations.md  short page with the two main animations
DISCUSSION.md  discussion and limitations
all_to_all/    all-to-all model: serial and MPI programs, six conditions, symmetry breaking, scaling
ring/          ring coupling with halo exchange between ranks
community/     16 communities on a ring: program, data from Discovery, figures, independent check
```

Each program folder is self-contained: compile and run from inside it. The one exception is `ring/ring.sl`, which also uses the serial program built in `all_to_all/`.

| Folder | Files | Purpose |
|---|---|---|
| `all_to_all/` | `kuramoto.c/.h`, `kuramoto.in` | Serial all-to-all program and its input |
| | `kuramoto_mpi.c/.h`, `kuramoto_mpi.sl`, `scale.sl` | MPI program, correctness job, scaling job |
| | `run_conditions.sh`, `sweep.sh` | Run the six conditions; run the K/K_c sweep |
| | `plot_conditions.py`, `plot_sweep.py`, `plot_scaling.py`, `symmetry_break.py` | Figures and animation |
| `ring/` | `kuramoto_ring.c/.h`, `ring.in`, `ring.sl` | Ring program, input, test job |
| `community/` | `kuramoto_comm.c/.h`, `comm.in`, `comm.sl` | Community program, input, job that runs the tests, the four demo runs, the sweep, and the timing |
| | `plot_comm.py`, `ref_comm.py` | Figures and animation; independent numpy check |
| | `comm_data/`, `results/comm_14315924.out` | Data and log from the Discovery run |

## 7. How to run

**All-to-all serial program and its figures (any computer with a C compiler and Python).**
```
cd all_to_all
pip3 install numpy matplotlib pillow          # ffmpeg is optional (for .mp4 output)
gcc -O -o kuramoto kuramoto.c -lm
./kuramoto                                    # reads kuramoto.in
chmod +x run_conditions.sh sweep.sh
./run_conditions.sh                           # six conditions, writes conditions/
python3 plot_conditions.py                    # animation and figures in results/
python3 symmetry_break.py
./sweep.sh && python3 plot_sweep.py
```

**MPI programs (need MPI; run on a cluster such as USC CARC Discovery).** Edit the `#SBATCH -A` line in each `.sl` file to your own allocation account first.
```
cd all_to_all
mpicc -O -o kuramoto_mpi kuramoto_mpi.c -lm
gcc   -O -o kuramoto     kuramoto.c     -lm
sbatch kuramoto_mpi.sl      # serial-versus-MPI check
sbatch scale.sl             # all-to-all scaling; then: python3 plot_scaling.py scale_<jobid>.out

cd ../ring
mpicc -O -o kuramoto_ring kuramoto_ring.c -lm
sbatch ring.sl              # ring tests (uses ../all_to_all/kuramoto)

cd ../community
mpicc -O -o kuramoto_comm kuramoto_comm.c -lm
sbatch comm.sl              # tests, demo runs, sweep, timing (FAST=1 sbatch comm.sl for a quick small version)
```
`comm.sl` writes `comm_data/` inside `community/`. The folder shipped with this repo holds the data from the Discovery run, so `python3 plot_comm.py` run inside `community/` reproduces the community figures without Discovery.

## 8. Status and limitations

**Implemented:** all-to-all MPI program with a collective reduction; ring and community programs with point-to-point neighbor exchange; validation; scaling studies on Discovery; Python visualization.

**Known limitations:**
- Brain-state labels are loose analogues: the model has no anatomy, no frequency bands, and nothing is compared with data.
- The community wiring is invented, and the community results come from one network design (a ring of 16 equal communities).
- The community sweep has only 3 seeds per cell.
- Scaling was measured on a single node.

The full discussion and limitations are in [DISCUSSION.md](DISCUSSION.md).

## Works cited

Acebrón, J. A., Bonilla, L. L., Pérez Vicente, C. J., Ritort, F., & Spigler, R. (2005). The Kuramoto model: A simple paradigm for synchronization phenomena. *Reviews of Modern Physics, 77*(1), 137–185. https://doi.org/10.1103/RevModPhys.77.137

Breakspear, M., Heitmann, S., & Daffertshofer, A. (2010). Generative models of cortical oscillations: Neurobiological implications of the Kuramoto model. *Frontiers in Human Neuroscience, 4*, 190. https://doi.org/10.3389/fnhum.2010.00190

Carhart-Harris, R. L. (2018). The entropic brain - revisited. *Neuropharmacology*. PMID 29548884.

Carhart-Harris, R. L., Leech, R., Hellyer, P. J., Shanahan, M., Feilding, A., Tagliazucchi, E., Chialvo, D. R., & Nutt, D. (2014). The entropic brain: A theory of conscious states informed by neuroimaging research with psychedelic drugs. *Frontiers in Human Neuroscience, 8*, 20. https://doi.org/10.3389/fnhum.2014.00020

Cocchi, L., Gollo, L. L., Zalesky, A., & Breakspear, M. (2017). Criticality in the brain: A synthesis of neurobiology, models and cognition. *Progress in Neurobiology, 158*, 132–152. https://doi.org/10.1016/j.pneurobio.2017.07.002

D'Andrea, A., Croce, P., O'Byrne, J., Jerbi, K., Pascarella, A., Raffone, A., Pizzella, V., & Marzetti, L. (2024). Mindfulness meditation styles differently modulate source-level MEG microstate dynamics and complexity. *Frontiers in Neuroscience, 18*, 1295615. https://doi.org/10.3389/fnins.2024.1295615

Gómez-Gardeñes, J., Zamora-López, G., Moreno, Y., & Arenas, A. (2010). From modular to centralized organization of synchronization in functional areas of the cat cerebral cortex. *PLoS ONE, 5*(8), e12313. https://doi.org/10.1371/journal.pone.0012313

Gropp, W., Lusk, E., & Skjellum, A. (2014). *Using MPI: Portable parallel programming with the Message-Passing Interface* (3rd ed.). MIT Press.

Herzog, R., Mediano, P. A. M., Rosas, F. E., Lodder, P., Carhart-Harris, R., Sanz Perl, Y., Tagliazucchi, E., & Cofre, R. (2023). A whole-brain model of the neural entropy increase elicited by psychedelic drugs. *Scientific Reports, 13*, 6244. https://doi.org/10.1038/s41598-023-32649-7

Lutz, A., Greischar, L. L., Rawlings, N. B., Ricard, M., & Davidson, R. J. (2004). Long-term meditators self-induce high-amplitude gamma synchrony during mental practice. *Proceedings of the National Academy of Sciences, 101*(46), 16369–16373. https://doi.org/10.1073/pnas.0407401101

Nakano, A. (2026). *CSCI 596: Scientific computing and visualization* [Course website and source code, including the parallel molecular dynamics program pmd.c]. University of Southern California. https://aiichironakano.github.io/cs596-code.html

O'Byrne, J., & Jerbi, K. (2022). How critical is brain criticality? *Trends in Neurosciences, 45*(11), 820–837. https://doi.org/10.1016/j.tins.2022.08.007

Papo, D. (2016). Commentary: The entropic brain: A theory of conscious states informed by neuroimaging research with psychedelic drugs. *Frontiers in Human Neuroscience, 10*, 423. https://doi.org/10.3389/fnhum.2016.00423

Pascarella, A., Thölke, P., Meunier, D., O'Byrne, J., Lajnef, T., Raffone, A., Guidotti, R., Pizzella, V., Marzetti, L., & Jerbi, K. (2025). Meditation induces shifts in neural oscillations, brain complexity, and critical dynamics: Novel insights from MEG. *Neuroscience of Consciousness, 2025*(1), niaf047. https://doi.org/10.1093/nc/niaf047

Schmidt, R., LaFleur, K. J. R., de Reus, M. A., van den Berg, L. H., & van den Heuvel, M. P. (2015). Kuramoto model simulation of neural hubs and dynamic synchrony in the human cerebral connectome. *BMC Neuroscience, 16*, 54. https://doi.org/10.1186/s12868-015-0193-z

Strogatz, S. H. (2000). From Kuramoto to Crawford: Exploring the onset of synchronization in populations of coupled oscillators. *Physica D: Nonlinear Phenomena, 143*(1–4), 1–20.

Tang, L.-H. (2011). To synchronize or not to synchronize, that is the question: Finite-size scaling and fluctuation effects in the Kuramoto model. *Journal of Statistical Mechanics: Theory and Experiment, 2011*(1), P01034. https://doi.org/10.1088/1742-5468/2011/01/P01034

Villegas, P., Moretti, P., & Muñoz, M. A. (2014). Frustrated hierarchical synchronization and emergent complexity in the human connectome network. *Scientific Reports, 4*, 5990. https://doi.org/10.1038/srep05990

Woodman, M. M., Pezard, L., Domide, L., Knock, S. A., Sanz-Leon, P., Mersmann, J., McIntosh, A. R., & Jirsa, V. (2014). Integrating neuroinformatics tools in TheVirtualBrain. *Frontiers in Neuroinformatics, 8*, 36. https://doi.org/10.3389/fninf.2014.00036
