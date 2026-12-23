const API = Dict{Module,Dict{Symbol,NamedTuple}}()
const MODULES = Dict{Module,Tuple{String,String}}()

function describe(mod, file, summary)
    MODULES[mod] = (file, summary)
    API[mod] = Dict{Symbol,NamedTuple}()
end

function entry(mod, name, signature, description, result, example; file=first(MODULES[mod]))
    lines = readlines(joinpath(ROOT, "src", file))
    pattern = Regex("^(?:(?:function |abstract type |struct |const )$(name)\\b|function $(name)\\(|$(name)\\(.*\\) = )")
    line = findfirst(s -> occursin(pattern, s), lines)
    isnothing(line) && error("No definition of $mod.$name in $file")
    source = "$BLOB/src/$file#L$line"
    API[mod][name] = (; signature, description, result, example, source)
end

const FIELDS = Dict(
    :tag=>"Full registry identifier.", :params=>"Nominal values or parameterization metadata.",
    :errors=>"Reported widths or matching error specifications, not fitted priors.",
    :bib=>"Citation text; registry DOIs are separated by newlines.",
    :bibs=>"Citations collected for this object.", :parameterization=>"Rule that binds the nuclear data.",
    :data=>"Original records, or tag and citation metadata for a bare response.",
    :method=>"Evaluator. Use `method(q2, inputs)` for bare responses and `method(q2)(inputs)` for form factors.",
    :poi=>"Names of parameters selected to vary.", :priors=>"Distributions of the active inputs.",
    :source=>"Independent parameter names, or a publication identifier for Bib.",
    :target=>"Replaced parameters; nothing for a nuclear parameterization.",
    :rules=>"Callable mapping from source values to targets or an evaluation closure.",
    :terms=>"Selected reduction row IDs.", :operators=>"Ordered nonrelativistic operator indices.",
    :wimp_spin=>"Common WIMP spin of the selected rows.", :doi=>"Digital object identifier.",
    :year=>"Publication year.", :title=>"Publication title.", :url=>"Publication URL.", :authors=>"Author names.",
)

function fields(T)
    rows = ["`$k` | `$(fieldtype(T,k))` | $(FIELDS[k])" for k in fieldnames(T)]
    return "\nField | Julia type | Meaning\n:-- | :-- | :--\n" * join(rows, "\n") * "\n"
end

function datatype(mod, name, description, example; file=first(MODULES[mod]))
    T = getfield(mod, name)
    signature = isabstracttype(T) ? "abstract type $name" :
        "$name(" * join(["$k::$(fieldtype(T,k))" for k in fieldnames(T)], ", ") * ")"
    result = isabstracttype(T) ? "Interface; use a concrete subtype." : "`$T`.\n$(fields(T))"
    entry(mod, name, signature, description, result, example; file)
end

describe(Nuclere, "types.jl", "Core interfaces and constructors. Start with a registry record, choose a matching rule, then configure an evaluator. The package also re-exports the common matching factories and log readers listed below.")
for (name, text, code) in [
    (:Data, "A record of numerical inputs and their provenance.", "DataRegistry.get_hadronic_data(\"radii.proton\") isa Data"),
    (:FormFactor, "An assembled evaluator with traceable inputs and a selectable inference view.", "WeakFormFactor.configure(\"133Cs\") isa FormFactor"),
    (:MatchMaker, "A mapping between parameter spaces, or a binding rule for nuclear data.", "AxialChargeSM() isa MatchMaker"),
    (:Nuclear, "Isotope-specific coefficients and their binding prescription.", "DataRegistry.get_nuclear_data(\"129Xe.M.plus\").params"),
    (:Hadronic, "One input with an optional measurement error. Read the table for units.", "DataRegistry.get_hadronic_data(\"axial.radius\").errors"),
    (:NuclearResponseParameterization, "Bind coefficients to a curried response rather than replacing a named target.", "Matchmakers.NuclearResponseParam0.rules((term_0=1., b=2.))(0.1)((;))"),
    (:WeakChargeMatching, "Map a mixing angle or quark coefficients to weak charges.", "WeakChargeSM.rules((sin2theta_W=0.23,))"),
    (:AxialMatching, "Produce proton and neutron axial charges.", "m = AxialChargeSM(); m.rules(m.params)"),
    (:ScalarMatching, "Map scalar and gluon inputs to one- or two-body charges.", "ScalarChargeDirect().rules(0.02, (CSu=1.,))"),
    (:TensorMatching, "Contract tensor charges with Wilson coefficients.", "TensorChargeDirect().rules((CTu=1.,))"),
    (:QuarkToNucleonMatching, "Define a custom map, for instance from a single interaction to an operator coefficient.", "m = QuarkToNucleonMatching(:g, p -> (c1_p=p.g,), :c1_p, (g=1.,), (;), \"\")\nm.rules(m.params)"),
]
    datatype(Nuclere, name, text, code)
end

const D = DataRegistry
describe(D, "DataRegistry.jl", "Discover tags and read TOML on demand. The bundled tables are selected by default; a batch preserves request order and reads one table once.")
datatype(D, :ResponseMetadata, "A lightweight listing, without the response coefficients.", "first(DataRegistry.list_responses(\"129Xe\"))")
entry(D, :set_data_path, "(path::String)", "Select an existing directory containing the registry TOMLs for subsequent calls in this process. Already bound evaluators retain their inputs.", "`String`: selected directory.", "DataRegistry.set_data_path(joinpath(dirname(pathof(Nuclere)), \"data\"))")
entry(D, :get_data_versions, "()", "Read the active catalog without fetching external publications.", "`Dict{String,Any}` with meta, nuclear and hadronic versions, conventions, proposed versions and DOI-indexed bibliography.", "keys(DataRegistry.get_data_versions())")
entry(D, :list_isotopes, "()", "Discover sorted mass-number-first target names.", "`Vector{String}`.", "DataRegistry.list_isotopes()")
entry(D, :list_responses, "(isotope::String[, response_type::String])", "Select an isotope and optionally restrict the channel prefix, e.g. `M.` or `SigmaPrime.p`.", "`Vector{ResponseMetadata}` with `tag` and `bib`.", "DataRegistry.list_responses(\"129Xe\", \"M.\")")
entry(D, :get_isotope_info, "(isotope::String)", "Look up a target by its mass-number-first name.", "`NamedTuple`: mass number A, proton count Z, neutron count N, tabulated spin J, atomic mass M in u and oscillator length b in fm.", "DataRegistry.get_isotope_info(\"19F\")")
for (name, T, tag, text) in [
    (:get_hadronic_data, Hadronic, "scalar.proton.u", "Dotted quantity path. Scalar leaves store `params.value` and optional `errors.error`. Derived citation records have no value."),
    (:get_nuclear_data, Nuclear, "129Xe.M.plus", "Full isotope and channel tag. The returned parameterization determines how to bind the coefficients."),
]
    entry(D, name, "(identifiers::Union{String,Vector{String}})", text * " Pass a vector for a batch.",
          "`$T` or `Vector{Data}` of these records.\n$(fields(T))", "DataRegistry.$name(\"$tag\").params")
end

const A = Assembly
describe(A, "Assembly.jl", "Combine records without mutating them. Use named tuples for configured models and the dictionary overloads for custom assembly. Errors describe data; priors describe a fit.")
entry(A, :build_formfactor, "(; data::Vector, params::Dict=Dict(), priors::Dict=Dict(), priors_overrides::Dict=Dict(), poi_names::Vector{String}=String[], method::Function=identity, type::Union{Type,Nothing}=nothing)",
    "Supply nonempty records, additional parameters, starting distributions and replacements. Select string keys to vary. The callable and optional type label are preserved, not invoked.",
    "`NamedTuple`: data, params and all_params, priors, poi_params, poi_priors, poi_names, bibliography, method and type. This does not construct a concrete FormFactor.",
    "Assembly.build_formfactor(data=[Dict(\"a\"=>1.)], poi_names=[\"a\"]).poi_params")
entry(A, :merge_params_safe, "(data_list::Vector, additional_params::Dict=Dict())", "Combine dictionaries or records with params plus extra named values. Conflicting record values raise an error.", "`Dict{String,Any}` of nominal values.", "Assembly.merge_params_safe([Dict(\"a\"=>1)], Dict(\"b\"=>2))")
entry(A, :merge_errors, "(error_list::Vector, data_names::Vector=String[])", "Take the first non-nothing width per key from ordered mappings. Optional source labels do not affect precedence.", "`Dict{String,Any}` of raw errors.", "Assembly.merge_errors([(a=0.1,), (a=0.2,)])")
entry(A, :merge_bibliographies, "(bib_list::Vector)", "Flatten strings or vectors of citation blocks, splitting newline-delimited records.", "Sorted unique `Vector{String}`.", "Assembly.merge_bibliographies([\"b\\na\", \"a\"])")
entry(A, :build_priors, "(params::NamedTuple, errors::NamedTuple)\nbuild_priors(error_dict::Dict)", "Named widths set Normal distributions about nominal values. Zero gives Dirac, explicit nothing gives Uniform(-1,1); absent keys stay fixed. The dictionary overload centers positive widths at zero. Bound pairs imply a midpoint and quarter-range standard deviation.", "`NamedTuple` or `Dict{String,Distribution}` of distributions.", "Assembly.build_priors((a=2., b=3.), (a=0.1,))")
entry(A, :set_poi, "(ff::FormFactor, names::Vector{Symbol}; priors::Union{Nothing,NamedTuple}=nothing)\nset_poi(params::Dict, priors::Dict, poi_names::Vector)", "Select active names, optionally supplying distributions for all selected inputs. In the dictionary form use string keys for nominals, distributions and selection.", "New form factor of the same concrete type with `poi` and `priors` replaced; dictionary form returns a `NamedTuple` of poi_params, poi_priors, all_params and poi_names.", "f = WeakFormFactor.configure(\"133Cs\")\nAssembly.set_poi(f, [:Qwp]).priors")
entry(A, :set_priors, "(priors::Dict, overrides::Dict)", "Overlay replacement distributions on a dictionary. For a model use `set_poi` with the priors keyword.", "`Dict` with updated distributions.", "p = Assembly.build_priors(Dict(\"a\"=>0.1))\nAssembly.set_priors(p, Assembly.build_priors(Dict(\"a\"=>0.2)))")

const B = Bibliography
describe(B, "Bibliography.jl", "Process identifiers locally. Only BibTeX formatting requires the active version catalog.")
datatype(B, :Bib, "Optional structured reference. `Bib(source::String)` leaves other fields unset. The formatter consumes strings, not Bib objects.", "Bibliography.Bib(\"local measurement\")")
entry(B, :dedup_bibs, "(bibs::Vector{String})", "Compare stripped citation strings without case, keeping the first spelling.", "`Vector{String}` in encounter order.", "Bibliography.dedup_bibs([\"A\", \"a\"])")
entry(B, :sort_bibs, "(bibs::Vector{String})", "Order citation identifiers case-insensitively.", "`Vector{String}` in lexical order.", "Bibliography.sort_bibs([\"b\", \"A\"])")
entry(B, :format_bibliography, "(bibs::Vector{String}, format::Symbol)", "Flatten and deduplicate blocks. Choose `:plain`, `:markdown` or `:bibtex`. Unknown catalog keys raise KeyError for BibTeX.", "`String` containing the requested export.", "Bibliography.format_bibliography([\"10.1103/PhysRevD.102.074018\"], :bibtex)")

const M = Matchmakers
describe(M, "Matchmakers.jl", "Use weak constants directly. Construct hadronic matchers after choosing a registry. Each rule consumes a named tuple, optionally preceded by q² in fm⁻².")
for (name, T, text, args, input) in [
    (:WeakChargeSM, WeakChargeMatching, "Mixing angle sin2theta_W → Qwp and Qwn.", "", "(sin2theta_W=0.23,)"),
    (:WeakChargeDirect, WeakChargeMatching, "Vector coefficients CVu and CVd → Qwp and Qwn.", "", "(CVu=0.2,CVd=-0.3)"),
    (:AxialChargeSM, AxialMatching, "Use the tabulated neutral-current signs with the three proton spin fractions.", "()", "m.params"),
    (:AxialChargeDirect, AxialMatching, "Vary CAu, CAd and CAs with the shared spin fractions. Exchange u and d for neutrons.", "()", "(CAu=1.,CAd=-1.,CAs=0.)"),
    (:ScalarChargeDirect, ScalarMatching, "Bind scalar fractions and slopes; include_two_body enables pion and trace charges in addition to fp and fn.", "(; include_two_body::Bool=true)", "0.02, (CSu=1.,)"),
    (:TensorChargeDirect, TensorMatching, "Map CTu, CTd, CTs onto gT_p and gT_n with a common strange charge.", "()", "(CTu=1.,)"),
]
    call = isempty(args) ? string(name) : "$name()"
    entry(M, name, args, text, "`$T`$(isempty(args) ? " constant (no constructor arguments)" : "").\n$(fields(T))", "m = $call\nm.rules($input)")
end
datatype(M, :WeakChargeMatcher, "Alias of WeakChargeMatching for defining new rules.", "Matchmakers.WeakChargeMatcher === WeakChargeMatching")
datatype(M, :AxialChargeMatcher, "Alias of AxialMatching for defining new rules.", "Matchmakers.AxialChargeMatcher === AxialMatching")
for (name, formula) in [(:NuclearResponseParam0,"exp(-u/2) P(u), u=q²b²/2"), (:NuclearResponseParamY,"exp(-y) P(y), y=q²b²/4"), (:NuclearResponseParam2Y,"exp(-2y) P(y), y=q²b²/4")]
    entry(M, name, "", "Constant implementing $formula. Bind `term_i` coefficients and length `b` in fm as a NamedTuple, then pass a real q² and optional NamedTuple overrides.", "`NuclearResponseParameterization`; its rules return a curried function yielding a scalar.", "m = Matchmakers.$name\nm.rules((term_0=1.,b=2.))(0.02)((;))")
end

const R = NuclearResponse
describe(R, "NuclearResponse.jl", "Bind a registered polynomial or density rule. Bare responses take a scalar q² in fm⁻² and optional named overrides; broadcast the method for grids.")
const bare = "r = NuclearResponse.get_nuclear_response(\"129Xe\", \"M.plus\")"
datatype(R, :DataMetadata, "Response input identity, without a second copy of its coefficients.", "$bare\nfirst(r.data)")
datatype(R, :NuclearResponseData, "Namespaced coefficients, raw errors and the callable response.", "$bare\nr.method(0.02)")
entry(R, :get_nuclear_response, "(isotope::String, response_type::String)\nget_nuclear_response(nuclear_data::Nuclear)", "Use the mass-first target and channel suffix, or pass a fetched record to avoid a second read. The method returns a scalar fit or density-derived named matrices.", "`NuclearResponseData`.\n$(fields(R.NuclearResponseData))", "$bare\nr.method.([0.,0.02])")

const S = SpinFactors
describe(S, "SpinFactors.jl", "Square signed multipoles only after forming isospin combinations. The transverse and longitudinal projections retain a signed interference term.")
const spin = "s = SpinFactors.configure(\"129Xe\", :transverse)"
const channel = "Use a mass-first isotope and `:transverse` or `:longitudinal` channel."
datatype(S, :SpinFactorModel, "Assembled spin response, with selectable priors.", "$spin\ns.method(0.02)((;))")
entry(S, :configure, "(isotope::String, channel::Symbol; include_delta::Bool=true)", "$channel Both positional inputs may instead be keywords. include_delta toggles the axial radius correction.", "`SpinFactorModel`; method returns a NamedTuple S00, S01, S11 of scalar or grid values.\n$(fields(S.SpinFactorModel))", "$spin\ns.method([0.,0.02])((;))")
entry(S, :nucleon_basis, "(spin::NamedTuple)", "Convert evaluated S00, S01, S11 to pure proton and neutron responses by adding or subtracting interference.", "`NamedTuple` with Sp and Sn of the same shape.", "$spin\nSpinFactors.nucleon_basis(s.method(0.02)((;)))")
entry(S, :spin_structure_factor, "(isotope::String, channel::Symbol, component::Symbol)", "$channel Select `:S00`, `:S01` or `:S11`.", "`Function` of q² returning the nominal component.", "SpinFactors.spin_structure_factor(\"129Xe\", :transverse, :S11)(0.02)")
entry(S, :spin_structure_factors, "(isotope::String)", "Bind both projections for a mass-first target.", "`NamedTuple` with transverse and longitudinal; each contains S00, S01 and S11 functions of q².", "SpinFactors.spin_structure_factors(\"129Xe\").longitudinal.S00(0.02)")

const ff_fields = "Call `method(q2)(inputs)` with nonnegative q² in fm⁻² (Real or array) and a NamedTuple of active values. Use `(; )` for defaults."
for (mod, stem, T, purpose, args, mapping, inputs, draw) in [
    (WeakFormFactor, "weak", Nuclere.CEvNSWeakFormFactor, "Normalized weak amplitude from coherent and spin-orbit responses.", ", nuclear_tags::Vector{String}, hadronic_tags::Vector{String}", "Replace Qwp and Qwn with WeakChargeSM or WeakChargeDirect. Optional tag vectors default to the complete required channel and hadronic sets; only their order may differ.", "\"133Cs\"; matchmaker=WeakChargeSM", "(sin2theta_W=0.23,)"),
    (ChargeFormFactor, "charge", Nuclere.CEvNSChargeFormFactor, "Electric amplitude normalized by proton number.", "", "Use the radius matcher to replace mean-square r2Ep by the rms radius rp in fm.", "\"133Cs\"; matchmaker=ChargeFormFactor.ProtonRadius()", "(rp=0.84,)"),
    (AxialFormFactor, "axial", Nuclere.CEvNSAxialFormFactor, "Quadratic transverse axial response.", ", include_delta::Bool=true", "Match gA_p and gA_n with AxialChargeSM() or AxialChargeDirect(). Disable include_delta for bare spin factors.", "\"129Xe\"; matchmaker=AxialChargeSM()", "(;)"),
    (ScalarFormFactor, "scalar", Nuclere.CEvNSScalarFormFactor, "Unsquared scalar amplitude.", ", include_two_body::Bool=true", "Match fp, fn with ScalarChargeDirect(). The two-body option also needs fpi, fpi_theta, FPi and FEb. Use the same setting in the matcher.", "\"129Xe\"; matchmaker=ScalarChargeDirect()", "(CSu=1.,)"),
    (TensorFormFactor, "tensor", Nuclere.CEvNSTensorFormFactor, "Quadratic tensor response without external recoil factors.", "", "$channel Match gT_p and gT_n with TensorChargeDirect().", "\"129Xe\", :transverse; matchmaker=TensorChargeDirect()", "(CTu=1.,)"),
]
    describe(mod, "form_factors/cevns/$(stem)_form_factor.jl", "$purpose $ff_fields")
    positional = mod == TensorFormFactor ? "isotope::String, channel::Symbol" : "isotope::String"
    entry(mod, :configure, "($positional; matchmaker::Union{Nothing,MatchMaker}=nothing$args)",
        "Choose a mass-first isotope. Omit matchmaker for direct inputs. $mapping",
        "`$T`. $purpose Scalar or array matching the q² shape.\n$(fields(T))",
        "f = $(nameof(mod)).configure($inputs)\nf.method([0.,0.02])($draw)")
end
datatype(ChargeFormFactor, :ChargeMatching, "Charge-channel matching with original data attached.", "ChargeFormFactor.ProtonRadius().source")
entry(ChargeFormFactor, :ProtonRadius, "()", "Bind the proton radius record; square rp in fm to obtain r2Ep in fm².", "`ChargeMatching`.\n$(fields(ChargeFormFactor.ChargeMatching))", "ChargeFormFactor.ProtonRadius().rules((rp=0.84,))")

const U = WIMPNREFTMatching
const W = WIMPNuclearTensors
const F = WIMPNREFTFormFactors
const uv = "m = WIMPNREFTMatching.configure(terms=:VIII_5, params=(mG=100.,lambda3=1.,h3_u=1.))"
const filters = "wimp_spin::Union{Nothing,Real}=nothing, mediator_spin::Union{Nothing,Real}=nothing, mediator_charge::Union{Nothing,Symbol}=nothing"
const selection = "Filter by WIMP and mediator spin in units of ℏ and mediator charge `:charged` or `:uncharged`. Nothing leaves a filter open."
describe(U, "form_factors/wimp_nreft/wimp_matching.jl", "Reduce compatible quark-level interactions to nucleon coefficients. The term index identifies the mediator mass key, vertices, current and induced operators.")
datatype(U, :WIMPMatching, "Indexed matcher. Standalone rules take q² in fm⁻² and inputs including m_chi in GeV.", "$uv\nm.operators")
entry(U, :term_index, "(; $filters)", selection, "`NamedTuple` keyed by row ID; each entry gives spins, charge, mass key, vertices a and b, current and operator tuple ops.", "WIMPNREFTMatching.term_index(wimp_spin=1//2).VIII_5")
entry(U, :configure, "(; terms=nothing, $filters, hadronic_mode::Symbol=:quark, params::NamedTuple=(;))", "$selection Choose a Symbol or iterable of row IDs, or all filtered rows with a single WIMP spin. Supply positive mediator masses in GeV and optional vertices in params. Use `:quark` for flavor labels or `:universal` to tie flavors.", "`WIMPMatching`; rules return named nucleon coefficients.\n$(fields(U.WIMPMatching))", "$uv\nm.rules(0.02, (m_chi=50.,))")
const prescription = "Select a mass-first isotope. Use `:auto` for Anand densities with whole-target fallback, `:fitzpatrick` for densities only or `:hoferichter` for the alternative fits."
describe(W, "form_factors/wimp_nreft/wimp_w_tensors.jl", "Nuclear-only W in proton/neutron order. No Wilson coefficients, speeds or WIMP masses enter. $ff_fields")
const matrix_fields = fields(Nuclere.WIMPNREFTResponseMatrix)
entry(W, :configure, "(isotope::String; prescription::Symbol=:auto)", prescription, "`WIMPNREFTResponseMatrix`; evaluation gives a NamedTuple of available 2×2 matrices per point, or missing on numerical rejection.\n$matrix_fields", "w = WIMPNuclearTensors.configure(\"19F\")\nw.method(0.02)((;)).M")
entry(W, :w_tensors_at_q2, "(isotope::String, q2::Union{Real,AbstractArray}; prescription::Symbol=:auto)", "$prescription Pass q² in fm⁻² for a one-shot nominal evaluation.", "NamedTuple of 2×2 channel matrices, or array of such tuples. Invalid numerical samples yield missing.", "WIMPNuclearTensors.w_tensors_at_q2(\"19F\", 0.02).M")
describe(F, "form_factors/wimp_nreft/wimp_nreft_form_factors.jl", "Combine nuclear tensors with particle kinematics. Configure F before applying coefficients, or evaluate the full contraction. $ff_fields")
for (name, matcher, result, draw) in [
    (:configure, "WIMPMatching", "coupling-independent matrix F with two axes of length twice the operator count followed by grid dimensions", "(;)"),
    (:configure_amplitude, "MatchMaker", "real squared amplitude c†Fc, scalar or grid; a custom matcher may supply coefficients instead", "(c1_p=1.,)"),
]
    entry(F, name, "(isotope::String; m_chi::Real, v_rel::Real, wimp_spin=nothing, operators=nothing, prescription::Symbol=:auto, matchmaker::Union{Nothing,$matcher}=nothing)",
        "$prescription Supply mass in GeV and speed in units of c. Optional spin (Real, default 1/2) and distinct operator indices (integer iterable, default available basis) are inferred from indexed matching when supplied." * (name == :configure ? " Isotope may also be a keyword." : ""),
        "`WIMPNREFTResponseMatrix`; evaluation gives a $result. Invalid points return missing or missing slices.\n$matrix_fields",
        "f = WIMPNREFTFormFactors.$name(\"19F\"; m_chi=50., v_rel=0.002, operators=(1,))\nf.method(0.01)($draw)")
end
entry(F, :available_operators, "(isotope::String; prescription::Symbol=:auto, wimp_spin::Real=1//2)", "$prescription Spin one also admits O17 and O18 where supported.", "`Tuple` of supported integer indices.", "WIMPNREFTFormFactors.available_operators(\"19F\")")
const ops = "The optional operator iterable determines order; defaults to 1 and 3–15, with proton before neutron for each."
entry(F, :coupling_order, "([operators::Tuple])", ops, "`Tuple` of coefficient symbols.", "WIMPNREFTFormFactors.coupling_order((1,4))")
entry(F, :couplings_to_vector, "(c::NamedTuple[, operators::Tuple])", "Pack finite named coefficients, filling absent ones with zero. $ops", "`Vector` of numeric coefficients.", "WIMPNREFTFormFactors.couplings_to_vector((c1_p=1.,), (1,))")
entry(F, :vector_to_couplings, "(c::AbstractVector[, operators::Tuple])", "Unpack exactly two finite entries per operator. $ops", "`NamedTuple` keyed by coefficient symbols.", "WIMPNREFTFormFactors.vector_to_couplings([1.,0.], (1,))")
entry(F, :v_transverse_squared, "(v_rel::Real, q2_gev2::Real, reduced_mass_gev::Real)", "Pass speed in units of c, q² in GeV² (not fm⁻²) and positive WIMP–target reduced mass in GeV. Outside the elastic domain this utility throws DomainError.", "Dimensionless `Real` transverse speed squared.", "WIMPNREFTFormFactors.v_transverse_squared(0.002, 0.0001, 10.)")

const H = Helpers
describe(H, "Helpers.jl", "Bind oscillator densities or draw pointwise prior bands. Only plotting calls require `using Plots`. The convenience plots take momentum in GeV, not the evaluator's q² in fm⁻².")
entry(H, :AnandDensity, "(rows::Vector{<:NamedTuple}, J::Real, T::Real)", "Bind density quantum numbers L, tau, Np, jp2, N and j2 with target spin J and isospin T. Supply rho_i and b through the rule's parameters.", "`NuclearResponseParameterization`; its bound evaluator returns a NamedTuple of W matrices.", "d = DataRegistry.get_nuclear_data(\"19F.Anand.OBDM\")\np = d.parameterization.params\nm = Helpers.AnandDensity(p.rows, p.J, p.T)\nm.rules(d.params)(0.01)((;)).M"; file="helpers/anand_density.jl")
entry(H, :prior_band, "(evaluate::Function, priors::NamedTuple; draws::Integer=1000, coverage::Real=90, rng::AbstractRNG=Xoshiro(42))", "Pass a vector-valued function of a named draw, its distributions, positive sample count, central percentage and random generator.", "`NamedTuple`: nominal vector and band with lower, median and upper vectors; band is nothing when fixed.", "f = WeakFormFactor.configure(\"133Cs\")\nHelpers.prior_band(f.method([0.,0.02]), f.priors; draws=50)")
for (name, obj, setup, args, what) in [
    (:plot_response_band,"response::NuclearResponseData",bare,"r","Plot a signed bare response."),
    (:plot_spin_bands,"spin::SpinFactorModel",spin,"s","Plot the three isospin components."),
    (:plot_ff_band,"ff::FormFactor","f = WeakFormFactor.configure(\"133Cs\")","f","Plot the squared modulus of an amplitude."),
    (:plot_axial_band,"ff::FormFactor","f = AxialFormFactor.configure(\"133Cs\")","f","Plot the quadratic axial result without squaring again."),
    (:plot_prior_band,"evaluate::Function, params::NamedTuple, priors::NamedTuple","f = WeakFormFactor.configure(\"133Cs\")\nhc = DataRegistry.get_hadronic_data(\"constants.hbarc\").params.value","f.method((q ./ hc).^2), f.params, f.priors","Supply a vector evaluator already bound to the grid, nominal inputs and their distributions."),
]
    options = name == :plot_spin_bands ? "" : ", show_fixed::Bool=true"
    entry(H, name, "($obj, q::AbstractVector, title::String; draws::Integer=1000, coverage::Real=90$options)",
        "$what Use momentum grid q in GeV, a panel title, draw count and central coverage percentage." *
        (isempty(options) ? "" : " Disable show_fixed to hide fixed inputs."),
        "`Plots.Plot` with the nominal curve and available pointwise bands.",
        "using Plots\nq = range(0.001,0.08; length=50)\n$setup\nHelpers.$name($args, q, \"Response\"; draws=50)"; file="helpers/plot_bands.jl")
end

const L = RuntimeLogs
describe(L, "runtime_logs.jl", "Inspect bounded in-memory event histories. Entries carry a UTC timestamp, message and context. Runtime entries also include severity. Reset affects the current Julia process.")
for (kind, limit) in (("runtime",500), ("activity",1000), ("test",2000))
    level = kind == "runtime"
    prefix = level ? "level::Symbol, " : ""
    args = level ? ":info, " : ""
    entry(L, Symbol("log_$(kind)!"), "($(prefix)message::AbstractString; context::NamedTuple=(;))",
        "Append a $kind message with optional structured context" * (level ? " and a severity symbol." : "."),
        "`nothing`; retains the latest $limit events.", "RuntimeLogs.log_$(kind)!($(args)\"selected\"; context=(isotope=\"19F\",))")
    entry(L, Symbol("get_$(kind)_log"), "()", "Read the current $kind log without modifying it.", "`Vector{NamedTuple}` snapshot in insertion order.", "RuntimeLogs.get_$(kind)_log()")
    entry(L, Symbol("reset_$(kind)_log!"), "()", "Clear the $kind history" * (level ? " and warning suppression keys." : "."), "`nothing`.", "RuntimeLogs.reset_$(kind)_log!()")
end
entry(L, :warn_once!, "(key::AbstractString, message::AbstractString; context::NamedTuple=(;))", "Emit and record the first message per key, then one suppression notice. Context provides structured details.", "`nothing`.", "RuntimeLogs.warn_once!(\"example\", \"Check the input\"; context=(q2=0.1,))")

function codemap()
    mods = sort([getfield(Nuclere,k) for k in names(Nuclere) if k != :Nuclere && getfield(Nuclere,k) isa Module]; by=nameof)
    owners = Dict(k=>m for m in mods for k in keys(API[m]) if k in names(Nuclere) && getfield(Nuclere,k) === getfield(m,k))
    root = """
    # Codemap

    [Types](Nuclere.md) define what travels between layers.
    [Modules](modules.md) lists the exported operations. Each module summary
    links to a page per endpoint with an example and its defining line.

    From | Via | To
    :-- | :-- | :--
    TOML | [DataRegistry](DataRegistry.md) | Nuclear or Hadronic
    Nuclear | [NuclearResponse](NuclearResponse.md) | signed multipoles or densities
    Sources | [Matchmakers](Matchmakers.md) | effective nucleon charges
    FormFactor | [Assembly](Assembly.md) | selected parameters and priors
    DOI blocks | [Bibliography](Bibliography.md) | publication entries

    ## Package shortcuts

    `using Nuclere` also imports the following bindings directly:

    """
    for k in sort(collect(keys(owners)))
        mod = nameof(owners[k])
        root *= "- [`$k`]($mod-$k.md) from `$mod`\n"
    end
    summary = "# Modules\n\n"
    groups = Any[]
    for mod in [Nuclere; mods]
        label = string(nameof(mod))
        file, intro = MODULES[mod]
        api = API[mod]
        expected = setdiff(names(mod), [nameof(mod)])
        if mod == Nuclere
            expected = setdiff(expected, nameof.(mods), keys(owners))
        else
            summary *= "## [$label]($label.md)\n\n$intro\n\n"
        end
        issetequal(keys(api), expected) || error("$label: reconcile exports $(symdiff(Set(expected), Set(keys(api))))")
        overview = "# $(mod == Nuclere ? "Types" : label)\n\n$intro\n\n[Source file]($BLOB/src/$file)\n\n"
        pages = Any["Summary" => "generated/$label.md"]
        for name in sort(expected)
            a = api[name]
            title = string(name)
            sig = startswith(a.signature, "abstract") || startswith(a.signature, title * "(") ? a.signature : title * a.signature
            block = startswith(a.example, "using Plots") ? "julia" : "@example"
            example = block == "julia" ? a.example : a.example * "\nnothing # hide"
            content = """
            ```julia
            $sig
            ```

            $(a.description)

            **Returns:** $(a.result)

            ## Example

            ```$block
            using Nuclere
            $example
            ```
            """
            body = "# `$label.$name`\n\n[Module summary]($label.md) · [Source]($(a.source))\n\n$content"
            push!(pages, replace(title, "_" => "\\_") => page("$label-$name", body))
            overview *= "- [`$name`]($label-$name.md) — $(a.description)\n"
        end
        for k in (:configure, :configure_amplitude)
            haskey(api, k) || continue
            a = api[k]
            overview *= "\n## $k\n\n```julia\n$k$(a.signature)\n```\n\n$(a.description)\n\n**Returns:** $(a.result)\n\n```julia\nusing Nuclere\n$(a.example)\n```\n"
        end
        page(label, overview)
        push!(groups, (mod == Nuclere ? "Types" : label) => pages)
    end
    return Any["Guide"=>page("codemap", root), first(groups),
               "Modules"=>Any["Directory"=>page("modules", summary), groups[2:end]...]]
end
