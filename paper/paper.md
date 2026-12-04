---
title: 'FERS: A library-centred platform for signal-level multistatic radar simulation'
tags:
  - C++
  - radar
  - simulation
  - research software
authors:
  - name: David Samuel Young
    affiliation: 1
    corresponding: true
    email: yngdav005@myuct.ac.za
  - name: Mogamat Yaaseen Martin
    affiliation: 1
  - name: Stephen Paine
    affiliation: 1
affiliations:
  - name: Department of Electrical Engineering, University of Cape Town, South Africa
    index: 1
date: 15 November 2026
lang: en-GB
header-includes:
  - '\clubpenalty=10000'
  - '\widowpenalty=10000'
bibliography: paper.bib
---

# Summary

The Flexible Extensible Radar Simulator (FERS) generates radar receiver signals
for developing signal-processing methods and studying target motion and
interference. From a scenario describing transmitters, receivers, moving
targets, antennas and waveforms, it computes signals travelling directly from
transmitters to receivers and signals reflected by targets. Multistatic radar
uses transmitters and receivers at different locations, so each signal path
contributes its own delay, strength and phase to the received signal.

A reusable C++ simulation library underlies both the desktop scenario editor
and command-line client, so researchers can carry a saved experiment from
interactive design to repeated execution. Receiver signals and their timing
information can then be stored for analysis or streamed to another program,
supporting workflows that combine scene construction with external radar
processing.

# Statement of need

In a passive-radar simulation, a recorded broadcast can supply the transmitted
waveform while simulated reference and surveillance channels feed
range–Doppler processing [@paine2019]. Studies that vary target motion, sensor
geometry or interference need consistent scenario descriptions and sampling
and amplitude metadata to keep their outputs interpretable.

FERS addresses this need through a shared simulation engine and saved scenarios
that preserve geometry, waveforms and receiver settings across interactive
design and repeated runs. Its receiver outputs carry the sampling and scaling
information required by the analysis, serving researchers who develop
radar-processing algorithms, investigate distributed sensors or compare
simulated and measured signals.

# State of the field

FERS's signal-level multistatic model was documented in Brooker's doctoral
thesis [@brooker2008], presented by @inggs2009, and developed in the later
journal account [@brooker2011]. The original batch workflow loaded XML
scenarios and formed complex receiver samples from pulsed signals and
continuous-wave (CW) signals represented as long waveforms, retaining coherent
summation of contributions from multiple transmitters.

RadarSimPy provides Python transmitter and receiver models, a C++ simulation
backend and baseband output, including mutual interference between radar
waveforms [@radarsimpy]. MATLAB Radar Toolbox combines radar-system models,
interactive design, signal processing and code-generation workflows within
MATLAB and Simulink [@radartoolbox]. For hardware-level studies,
@kannanthara2023 model a pulsed-Doppler radar's transmit, receive and processing
chains in MATLAB/Simulink and compare simulated range–Doppler maps with
measurements. Sionna RT computes radio-channel impulse responses from scene
geometry through differentiable ray tracing [@hoydis2023].

This redevelopment extracts a reusable C++ library with a C interface, adds a
Rust-backed desktop editor and shares scene state through XML and JSON. It
extends the inherited pulsed/CW processing with explicit frequency-modulated
CW (FMCW) and stepped-frequency CW (SFCW) models, a shared event/sample timeline,
and receiver-block metadata for HDF5 and live VITA 49.2 output. The choice to
extend FERS preserves its established propagation conventions and provides a
route for existing XML experiments as the interfaces and waveform models
evolve; a migration utility translates earlier scenario structures into the
maintained schema. The library and clients remain in one GPL-2.0-only codebase
[@fers].

# Software design

The C++ library, libfers, owns scenario construction, simulation and receiver
output (Figure \ref{fig:architecture}). We chose an in-process C interface to
give the C++ command-line client and Rust desktop backend a common calling
convention while keeping C++ types and exceptions inside the library. This
requires explicit ownership and release rules for contexts and returned data.
Clients load and edit scenes, select outputs, execute runs and retrieve
metadata through that boundary.

Scenarios place transmitters, receivers and targets on platforms with static
or time-varying position and orientation. Antenna patterns set directional
gains and target radar cross-sections weight target-reflected paths, while
operating schedules and receiver windows define when signals are transmitted
and observed. In the desktop application, researchers can inspect these
relationships through a three-dimensional view with motion playback, antenna
patterns and propagation-link previews, and export trajectories to KML for
geospatial inspection. Reusable assets collect platforms, waveforms, antennas
and timing definitions so that related experiments can share the same components.

![FERS workflow. The C interface connects the desktop and command-line clients
to a shared scenario and simulation engine and supports library embedding.
Receiver data and metadata support offline analysis through HDF5 and live
I/Q consumers through the FERS VITA profile.
](figures/fers_architecture.svg){#fig:architecture width=100%}

XML provides schema-validated scenario files for archiving and batch runs,
while JSON transfers structured scene data between the library and interactive
clients. Both populate the same scenario model, with saved random seeds
supporting replay of stochastic configurations. Maintaining both
representations requires serialization and consistency checks while allowing
interactive edits to become reusable batch inputs.

The library coordinates pulsed, CW, FMCW and SFCW components on a hybrid
event/sample timeline (Figure \ref{fig:runtime}). We use events for sparse
transmitter and receiver state changes and sample evolution for active
continuous signals, bringing both forms of activity onto one receiver time
base. Pulsed and streaming contributions can then interact within the same
receiver interval before configured receiver processing. This design requires
the runtime to retain source phase state and delayed contributions across
event boundaries.

Mode-specific source models supply sampled pulses, CW/FMCW complex envelopes
from files, generated tones or chirps and scheduled SFCW tone sweeps. For
FMCW, linear and triangular chirps provide parameterised alternatives to sampled
waveforms, and receiver settings select raw or dechirped output with a chosen
reference. SFCW sources retain their frequency-step and dwell schedules so
that downstream processing can recover a range profile from the emitted samples.

Shared free-space, narrowband propagation routines evaluate direct paths and
returns from point targets using platform geometry, antenna gain, propagation
delay and carrier phase. The transmitted waveform is evaluated at the delayed emission time,
connecting target motion and path length to the received phase and frequency.
Contributions are combined coherently, then the receiver applies the configured
waveform processing, filtering and rate conversion before thermal-noise
injection and output representation. This common path keeps signal and noise
conventions aligned across modes and output formats.

![Library runtime. Dashed arrows denote scheduling; solid arrows trace
mode-specific source contributions through shared propagation and receiver
processing. The hybrid timeline combines event boundaries with continuous
sample evolution, producing timestamped receiver data and mode metadata.
](figures/fers_runtime.svg){#fig:runtime width=100%}

The output interfaces preserve the information needed to interpret these
signals outside FERS. HDF5 stores paired in-phase and quadrature (I/Q) arrays
together with sample rates, time bounds and amplitude scales, which analysis
tools use to recover amplitudes. SFCW outputs describe the frequency grid and
dwell timing, while FMCW outputs record the applicable dechirp and
intermediate-frequency settings. For live integration, signal and context
packets in the FERS VITA 49.2 UDP profile identify each receiver stream and
its sampling times.

# Research impact statement

The research history of FERS includes studies of receiver frequency offsets
and interference in FM passive radar: @tong2013 introduced controlled offsets
between reference and surveillance channels to examine their effect on
range–Doppler maps, while @inggs2017 used recorded FM illumination to study
noise jamming and receiver null steering. Subsequent work examined jamming
and direct-signal cancellation [@paine2019] and developed SOARS, a FERS-derived
simulator with orbital propagation for space-debris modelling [@martin2021].

We used the shared library in recorded-FM passive-radar analysis, SFCW cable-loopback
comparisons and a moving-reflector FMCW study. In the passive-radar work,
paired clean and jammed scenes supplied reference and surveillance streams
to the same cancellation and range–Doppler chain, connecting controlled scene
changes to their effect on target visibility.

For the cable-loopback comparison, measured electrical delays were represented
as equivalent target paths, and a common analysis recovered delays from
recorded and simulated SFCW frequency responses. The moving-reflector study
combined a calibrated trajectory with matched acquisition timing to compare
recorded and simulated FMCW beat signals through the same range–Doppler
processor.

Public [examples](https://github.com/stpaine/FERS/tree/39e27ac1/examples)
pair saved scenarios with Python analyses that read HDF5 receiver samples and
metadata for pulsed/CW, FMCW and SFCW studies, alongside consumers for live
VITA streams. The [repository guides](https://github.com/stpaine/FERS/tree/39e27ac1/docs/wiki)
describe scenario construction, library integration and output interpretation
for researchers adapting these workflows.

# AI usage disclosure

The first author (D.S.Y.) used OpenAI Codex (CLI versions 0.120.0–0.157.1; GPT-5.4, GPT-5.5 and
GPT-6 Astra) to assist with code and test development, analysis, documentation,
figures, and manuscript drafting; he made all final technical and editorial
decisions, checked AI-assisted material against primary sources, source code
and executed results, and accepts full responsibility for the final content.

# Acknowledgements

This work was supported by a University Research Committee (URC) Block Grant
from the Faculty of Engineering and the Built Environment, University of Cape
Town. The authors declare no conflicts of interest.

# References
