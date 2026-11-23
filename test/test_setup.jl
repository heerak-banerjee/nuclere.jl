using Test
using Distributions: Normal
using ForwardDiff
using TOML

include("../src/Nuclere.jl")
using .Nuclere

const CF = Nuclere.CEvNSFormFactors
const WF = Nuclere.WeakFormFactor
const AF = Nuclere.AxialFormFactor
const ChF = Nuclere.ChargeFormFactor
const NR = Nuclere.NuclearResponses
