# Kuramoto synchrony in C/MPI: animations

CSCI 596 final project (USC, Fall 2026) by Merlyn George. A parallel C/MPI simulation of the Kuramoto model of coupled oscillators, with Python used only for visualization. The coupling conditions are loose analogies to brain states, not claims about real brains.

## Six coupling conditions

![Six coupling conditions](all_to_all/results/anim_conditions.gif)

The same 1000 oscillators at six coupling strengths. Each dot is one oscillator's phase on the circle: scattered dots mean no synchrony, and a tight clump means strong synchrony.

## Community network

![Community network](community/results/anim_network.gif)

Sixteen communities on a ring, each synchronizing internally and weakly linked to its neighbors. Color shows each community's phase, so you can watch synchrony spread, or form a rainbow (a twisted state) around the ring.

## More

- Full write-up with methods, results, limitations, and works cited: [README.md](README.md)
- Code: [all_to_all/](all_to_all), [ring/](ring), [community/](community)
