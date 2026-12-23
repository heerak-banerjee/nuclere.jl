using Test
using Distributions: Normal
using ForwardDiff
using TOML

using Nuclere

const WF = Nuclere.WeakFormFactor
const AF = Nuclere.AxialFormFactor
const ChF = Nuclere.ChargeFormFactor
