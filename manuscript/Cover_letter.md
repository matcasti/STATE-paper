Dear Editor,

We submit "A Systems Theory of Cardiac-Autonomic Trajectories and Equilibria: What heart rate variability can and cannot reveal about autonomic regulation" for consideration as a Research Article in *Computers in Biology and Medicine*.

Heart rate variability (HRV) is one of the most widely computed biomedical signals, yet it is usually reduced to static indices that cannot show how cardiac autonomic regulation responds to a challenge and recovers. The manuscript develops a computational framework in which autonomic regulation is a latent system of stochastic differential equations observed only through RR intervals, and derives what can and cannot be inferred from that signal. Five results bear on how HRV is modeled and analyzed:

- An identifiability result: if the sympathetic and parasympathetic coordinates are uncoupled and share a time scale, they cannot be separated from the RR series, however long the recording; distinct time scales or coupling make them observable in principle. In simulation, even when they are observable, the rates of a linear model fitted to resting records are poorly determined, although the reconstruction of the state is not.
- Exact results for a minimal bistable system (stationary law, mean first-passage time, critical forcing), checked against Monte Carlo simulation.
- In simulation, two systems that were barely distinguishable by baseline variability (AUC 0.56) or by peak reactivity (AUC 0.42) diverged after an identical challenge: sustained recovery in 100% versus 6.7% of 2,000 replicates per system, with similar rates when only an RR-like signal was observed and when the analyst's model and tolerance were estimated from a resting record (97.0% versus 6.0%).
- A harder comparison with a slow monostable system: fixed-time recovery indices ranked it as less recovered than the bistable system, although it returned in 98.8% of replicates over a 600-s horizon against 75%; long horizons and graded challenges, not single fixed-lag indices, tell slow recovery apart from no recovery.
- An empirical example on public wrist recordings of 35 adults under a laboratory stressor (PhysioNet; 25 with usable data), analysed with a specification committed to the repository before the descriptors were computed: the descriptors were computable from ordinary wearable data, 25 of 26 displaced episodes returned within the recovery period, and the number of episodes the stressor did not displace ranged from 10 to 27 of 45 across tolerances.

We think the manuscript suits *Computers in Biology and Medicine* because it is a computational analysis of a biomedical signal that the journal's readers model and process, and because it builds on recent work in the journal on generative state-space estimation of autonomic outflow from heart rate dynamics (Rosas et al., 2024) and on the reliability of short-term HRV indices (Raimondi et al., 2025). The paper also shows that recovery descriptors depend on tolerances that must be fixed before analysis, and states four falsifiable hypotheses for reactivity–recovery studies. The work is theoretical and computational; the empirical example is a secondary analysis of openly available, de-identified data, and no new data were collected. All code and results are openly available at https://github.com/matcasti/STATE-paper: an R pipeline regenerates every number, table and figure, and an R function computes the recovery descriptors from a user's own RR series.

A preprint of this manuscript is available on bioRxiv (https://doi.org/10.64898/2026.11.02.763675). The manuscript is not under consideration elsewhere, and all authors approve its submission. The authors declare no competing interests.

Sincerely,

Cristian Núñez-Espinosa (cristian.nunez@umag.cl), on behalf of all authors.\
Escuela de Medicina, Universidad de Magallanes, Avenida Bulnes 01855, Punta Arenas, Chile.
