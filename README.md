# RFImpairmentsModels.jl

[![](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliatelecom.github.io/RFImpairmentsModels.jl/dev/index.html)
[![.github/workflows/Test.yml](https://github.com/JuliaTelecom/RFImpairmentsModels.jl/actions/workflows/Test.yml/badge.svg)](https://github.com/JuliaTelecom/RFImpairmentsModels.jl/actions/workflows/Test.yml)


## Purpose 

This Julia package aims to propose digital baseband models for Radio Frequency (RF) impairments. These models are useful for Physical layer design  as a digital receiver chain requires often digital compensation of the impairments from both the transmitter and the receiver sides.
We propose state of the art models for different RF impairments models 
- I/Q mismatch (also called IQ imbalance) induced by the local oscillator 
- Carrier Frequency Offset, induced by the difference between the Tx oscillator and the Rx oscillators 
- Phase noise, induced by the Tx (or Rx) local oscillator
- Non linear Power amplifier models, with -for the moment- parametric models and that models the distortion induced by the power amplifier of the transmitter stage. 


## Documentation 

Documentation can be found [here](https://juliatelecom.github.io/RFImpairmentsModels.jl/dev/index.html) and have been generated with Documenter.


## Installation 

The package is in early development stage and not registered at the moment. You can still play and use it with, in `Pkg` mode 



        ] add  https://github.com/JuliaTelecom/RFImpairmentsModels.git

## Receiver DC offset and NR DFE experiment

`initDCOffset(i, q)` constructs a constant complex additive receiver offset in sample units. Apply it with `addDCOffset(x, model)`, `addDCOffset!(y, x, model)`, or `addDCOffset!(x, model)` for complex floating-point samples. See [the reviewed NR DFE experiment](experiments/nr-dc-dfe/README.md), [offline interactive report](experiments/nr-dc-dfe/report.html), and [qualification review](experiments/nr-dc-dfe/REVIEW.md). Python numerical results are simulated, not hardware measurements. Julia runtime qualification remains a separate gate.
