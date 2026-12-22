# data-raw/physionet/ — public data for the empirical example

Downloaded by `Rscript R/data/download-physionet.R` (run from the repository root). Not edited by hand.

**Source.** Roy, R., & Nuamah, J. (2026). *Neurophysiological Dataset of Stress Resilience During Human-Computer Interaction* (version 1.0.0). PhysioNet. https://doi.org/10.13026/x3vc-p627

**License.** Open Data Commons Open Database License v1.0 (ODbL). The files here are an unmodified subset of the original database and are shared under the same license.

```
data-raw/physionet/
├── demographicCDrisk.csv     one row per participant: ID, gender, age, ethnic background, CD-RISC score
└── PPG/
    └── <participant>/
        ├── IBI.csv           inter-beat intervals (Empatica E4): first row = start (Unix time), then seconds since start, interval (s)
        └── tags.csv          protocol event markers (Unix time), one per line
```

Only these light files are kept; EEG, fNIRS, eye tracking and the other wristband channels are not used.
