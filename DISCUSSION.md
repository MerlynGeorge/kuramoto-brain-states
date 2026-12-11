# Discussion and limitations

This file accompanies the [README](README.md). Citations are in the README's works cited.

## 1.  The Results 

**The code solves the model correctly.** The simulated order parameter r follows the large-N theory curve above the critical coupling K_c (Strogatz, 2000). At K/K_c = 1.5 it agrees with theory (0.830 measured at N = 1000 against 0.850 predicted; the seed-to-seed spread at that setting is about 0.014). The MPI programs reproduce the serial program, and the community program gives identical results on 1 to 16 ranks and agrees with an independent numpy implementation.

**Finite-size behavior appears as expected.** Below K_c, r is small but not zero, and the time fluctuations of r are largest near K_c (0.051 at K/K_c = 1.0, against 0.019 and 0.016 on either side). This matches the finite-size picture in which r is of order N^(-1/2) below K_c and the transition is rounded (Strogatz, 2000; Tang, 2011).

**Symmetry breaking is visible.** Over 60 seeds at K/K_c = 1.5, r was nearly the same each time (0.849 ± 0.014) while the final mean phase was spread around the circle. The equation has no preferred phase, and the random starting phases decide which one the population locks to.

**Community structure adds a second question.** Each community synchronizes by itself quickly (mean r_c about 0.84 to 0.93 in the four demo runs). Whether the communities line up with each other depends on the links between them. With no links they stay unrelated. With strong links (K_out = 2 K_c) they aligned within about t = 20. With medium links (K_out = K_c, one seed) the run settled into a twisted state in which every community was internally synchronized but the community phases wound once around the ring, so the alignment measure R_comm stayed low (0.32). The sweep over link number and strength shows alignment rising with both, with a large seed-to-seed spread in some cells.

**The parallel design works at the scale tested.** In the community program, only the phases of the linked oscillators cross rank boundaries. On one node of Discovery the speedup was about 14.9 on 16 ranks (efficiency 0.93), with communication about 6% of run time.

## 2. What this does and does not say about brains

The brain-state labels are a motivation. It is not a result of the modeling. The six K/K_c values were chosen as illustrative points on the coupling axis: three loosely echo patterns discussed in the entropic-brain and criticality literature (Carhart-Harris et al., 2014; Cocchi et al., 2017), and three are reference points of the model itself. Nothing here was fitted to or compared with recordings, so the simulations cannot tell us whether any real state sits near any of these couplings.

Several things in that literature are also contested. Critics question how the entropic-brain idea is framed (Papo, 2016) and how strongly brains can be said to operate near a critical point (O'Byrne & Jerbi, 2022). Also meditation findings differ between studies and styles (Lutz et al., 2004; D'Andrea et al., 2024; Pascarella et al., 2025). That is why the meditation label carries an asterisk. A simple Kuramoto population also has no notion of frequency bands, anatomy, delays, or excitation and inhibition, so "synchrony" here is a single number and not a measurement of any brain signal.

What the project supports: a clear, checked demonstration of how collective synchrony depends on coupling strength and community structure in a standard model, and of how that computation can be parallelized.

## 3. Limitations

**Model**
- Only the all-to-all Kuramoto model with Gaussian natural frequencies was studied. No time delays, noise, inhibitory coupling, or other frequency distributions.
- The community wiring is invented: 16 equal communities on a ring, with the same oscillator position linked across neighbors. Different wiring could give different results, and the community results should not be read as a statement about real brain connectivity.

**Numerics and statistics**
- Time stepping is forward Euler with Δt = 0.05. The check against a smaller step was done at one setting only (K/K_c = 1.5, N = 1000) and changed r by about 0.001.
- The six-condition table comes from one seed (13597) at N = 1000, run to t = 60. The measured and theory values differ by a larger amount at K/K_c = 1.15 (0.547 against 0.598) than at 1.5. Finite size and slow relaxation near K_c are plausible reasons, but I did not test them.
- The community sweep has 3 seeds per cell, and some cells show a large spread between seeds. I confirmed twisted states in the demo run and a few other cases. I did not inspect every large-spread cell, so the explanation for the others is untested.
- The community demo runs use one seed each, so the four-run comparison is an illustration and not a statistical result.

**Parallel performance**
- All scaling was measured on a single node (shared memory). Communication between nodes, which is where MPI costs usually grow, was not tested.
- The all-to-all weak-scaling efficiency declined from about 0.95 to 0.86 over the tested range. Communication share did not explain it, and I did not test other causes such as memory bandwidth, clock behavior, or other jobs on the node.
- One of the three 16-rank community timing runs was slower than the other two (communication share about 15%, against about 1%). The cause was not investigated.
- Communication time is measured on rank 0 and includes waiting for neighboring ranks, so it mixes transfer time and load imbalance.
- The community and all-to-all programs were not compared at equal problem size, so the scaling results are not a comparison of the two designs.
- The physics runs (N = 1000 to 1600) are small enough to run serially in seconds. The scaling tests use N = 1.6 million to give MPI something to do. MPI is demonstrated here, not needed for the physics studied.

## 4. What I would check next

- More seeds and finer K_out steps for the community sweep, and a search for what decides whether a seed ends aligned or twisted.
- A coupling-ramp experiment (increase K slowly, then decrease it) to look for lag between the two directions.
- A higher-order integrator, to test whether Euler's error matters near K_c.
- Multi-node scaling runs, and a profile of the weak-scaling decline.
- Other community layouts (for example, different sizes or a small-world arrangement) to see which community results depend on the ring.

## 5. Kuramoto models in brain research

In the studies cited, the main change from this project is the coupling. Each oscillator stands for a brain region, and the coupling between regions comes from measured anatomy and not from a made-up layout. Gómez-Gardeñes et al. (2010) modeled each cortical area of the cat as a phase oscillator with its own frequency, coupled through a weighted network whose link weights are axon densities. It was seen that synchronization moved from a modular pattern to one led by a few highly connected areas as coupling increased. Schmidt et al. (2015) used connections derived from diffusion imaging in humans and found that hub regions led the functional modules into synchrony. Villegas et al. (2014) ran the model on a human connectome network of 998 nodes. Breakspear et al. (2010) discuss what the Kuramoto model implies for cortical oscillations, and TheVirtualBrain is an example of a software platform for whole-brain network simulation (Woodman et al., 2014).

The typical pictures are different from my phase-circle animation. Schmidt et al. show region-by-region synchrony matrices at several coupling strengths and curves of synchrony within each module over time, with the hub nodes plotted separately. The synchrony within a module is closely related to my r_c, applied to real regions.

**Steps toward a truer visualization:**

Use a real connectivity matrix. Replace the ring of 16 communities with a published network, for example the cat cortical network of Gómez-Gardeñes et al. (four modules: visual, auditory, somatosensory-motor, fronto-limbic), which is small enough to test on a laptop. Each node becomes a region, and the coupling between nodes comes from the weights.
Draw the result on a brain layout. Place each node at an approximate anatomical position (a 2D schematic first), color it by phase, and scale the arrow by the region's synchrony, as in my network animation. The Python package nilearn has plotting functions for connectivity on a brain.
  
Add a synchrony matrix. Plot a region-by-region matrix of phase coherence, with regions ordered by module, at several coupling strengths.
Compare with data. Compute the same measures from real recordings (for example, phases from filtered EEG or MEG) and check whether the simulated pattern resembles the measured one. This is the step that would turn the brain-state labels from a motivation into a testable claim.

My community program only exchanges boundary phases between neighboring ranks, which works because the wiring is a ring. A real connectivity matrix links regions in an irregular pattern, so the communication would change (for example, each rank would need the phases of whichever regions its nodes connect to). A network of about 100 to 1000 regions is also small enough to simulate serially in seconds to minutes, so the parallel code would matter mainly for running many seeds and coupling values.