# 📚 nuclere.jl Documentation Index

## 🎯 Start Here

### For Immediate Use
1. **[WIMP_NREFT_QUICKSTART.md](WIMP_NREFT_QUICKSTART.md)** ⭐
   - 5-minute getting started guide
   - Common usage patterns
   - Quick examples
   - Troubleshooting

### For Complete Understanding
2. **[README.md](README.md)**
   - Package overview
   - Core concepts
   - Fit-ready form factors
   - Citations

3. **[WIMP_NREFT_IMPLEMENTATION.md](WIMP_NREFT_IMPLEMENTATION.md)**
   - Detailed technical reference
   - API functions
   - Design principles
   - Usage examples

---

## 📖 Comprehensive Guides

### WIMP NREFT Physics
- **[WIMP_NREFT_PROTON_NEUTRON_COUPLING.md](WIMP_NREFT_PROTON_NEUTRON_COUPLING.md)**
  - Why separate proton/neutron couplings?
  - 28 parameters explained
  - Isospin physics
  - Practical implications

### Implementation Details
- **[IMPLEMENTATION_SUMMARY_COMPLETE.md](IMPLEMENTATION_SUMMARY_COMPLETE.md)**
  - Complete feature overview
  - Usage examples (optimization, MC, Bayesian)
  - Performance characteristics
  - Future extensions
  - Integration pathways

### Matching Layer
- **[MATCHING_LAYER_ARCHITECTURE.md](MATCHING_LAYER_ARCHITECTURE.md)**
  - Matching layer design
  - Separation of concerns
  - User customization
  - Integration points

- **[MATCHING_LAYER_INTEGRATION_COMPLETE.md](MATCHING_LAYER_INTEGRATION_COMPLETE.md)**
  - Integration guide
  - Code examples
  - Testing approach
  - Future work

### Project Status
- **[WIMP_NREFT_IMPLEMENTATION.md](WIMP_NREFT_IMPLEMENTATION.md)**
  - Implementation status
  - What's included
  - What's not included
  - Future work

---

## ✅ Verification & Quality

### Testing Results
- **[FINAL_VERIFICATION_REPORT.md](FINAL_VERIFICATION_REPORT.md)** ⭐
  - All 21/21 tests PASSED
  - Comprehensive verification results
  - Performance characteristics
  - Integration pathways
  - Code quality metrics

### Completion Status
- **[PROJECT_COMPLETION_SUMMARY.md](PROJECT_COMPLETION_SUMMARY.md)** ⭐
  - What was accomplished
  - Test results summary
  - Usage examples
  - Next steps
  - Future extensions

- **[REFACTORING_COMPLETE.md](REFACTORING_COMPLETE.md)**
  - Refactoring completion summary
  - Architecture improvements
  - New structure
  - Benefits
  - Usage examples

---

## 💻 Code Reference

### Main Implementation
- **[`src/form_factors/wimp_nreft/wimp_nreft_form_factors.jl`](src/form_factors/wimp_nreft/wimp_nreft_form_factors.jl)** (600+ lines)
  - Complete WIMP NREFT implementation
  - Well-commented code
  - Comprehensive docstrings
  - API functions

### Matching Layer
- **[`src/form_factors/cevns/matching/weak_charge_matching.jl`](src/form_factors/cevns/matching/weak_charge_matching.jl)**
  - Weak charge matching implementation
  
- **[`src/form_factors/cevns/matching/axial_matching.jl`](src/form_factors/cevns/matching/axial_matching.jl)**
  - Axial coupling matching implementation

### Tests
- **[`test/test_wimp_nreft_proton_neutron.jl`](test/test_wimp_nreft_proton_neutron.jl)**
  - WIMP NREFT specific tests
  
- **[`test/test_matching_layer_integration.jl`](test/test_matching_layer_integration.jl)**
  - Matching layer integration tests

### Examples
- **[`examples/wimp_nreft_response_matrices.jl`](examples/wimp_nreft_response_matrices.jl)**
  - Ready-to-run examples

---

## 🗺️ Documentation Map by Use Case

### "I want to get started in 5 minutes"
→ [WIMP_NREFT_QUICKSTART.md](WIMP_NREFT_QUICKSTART.md)

### "I want to understand the physics"
→ [WIMP_NREFT_PROTON_NEUTRON_COUPLING.md](WIMP_NREFT_PROTON_NEUTRON_COUPLING.md) + [WIMP_NREFT_IMPLEMENTATION.md](WIMP_NREFT_IMPLEMENTATION.md)

### "I want to integrate with optimization"
→ [IMPLEMENTATION_SUMMARY_COMPLETE.md](IMPLEMENTATION_SUMMARY_COMPLETE.md) (see "Usage Examples" section)

### "I want to do Bayesian inference"
→ [IMPLEMENTATION_SUMMARY_COMPLETE.md](IMPLEMENTATION_SUMMARY_COMPLETE.md) (see "Example 4: Bayesian Inference")

### "I want to run Monte Carlo"
→ [WIMP_NREFT_QUICKSTART.md](WIMP_NREFT_QUICKSTART.md) (Pattern 4) + [IMPLEMENTATION_SUMMARY_COMPLETE.md](IMPLEMENTATION_SUMMARY_COMPLETE.md)

### "I want to extend the code"
→ [MATCHING_LAYER_ARCHITECTURE.md](MATCHING_LAYER_ARCHITECTURE.md) + [IMPLEMENTATION_SUMMARY_COMPLETE.md](IMPLEMENTATION_SUMMARY_COMPLETE.md) (Future Extensions)

### "I want to verify everything works"
→ [FINAL_VERIFICATION_REPORT.md](FINAL_VERIFICATION_REPORT.md)

### "I want a project overview"
→ [PROJECT_COMPLETION_SUMMARY.md](PROJECT_COMPLETION_SUMMARY.md)

---

## 📊 Document Statistics

| Document | Pages | Type | Purpose |
|----------|-------|------|---------|
| WIMP_NREFT_QUICKSTART.md | 10 | Guide | Quick start (5 min) |
| WIMP_NREFT_IMPLEMENTATION.md | 15 | Reference | Technical details |
| IMPLEMENTATION_SUMMARY_COMPLETE.md | 15 | Overview | Feature summary + examples |
| FINAL_VERIFICATION_REPORT.md | 11 | Report | Test results (21/21 ✅) |
| PROJECT_COMPLETION_SUMMARY.md | 13 | Summary | Project completion |
| MATCHING_LAYER_ARCHITECTURE.md | 8 | Design | Matching layer design |
| MATCHING_LAYER_INTEGRATION_COMPLETE.md | 10 | Guide | Integration guide |
| WIMP_NREFT_PROTON_NEUTRON_COUPLING.md | 12 | Physics | Physics background |
| README.md | 8 | Overview | Package description |

**Total Documentation**: ~100 pages of comprehensive guides

---

## 🔗 Quick Links

### Key Files by Purpose

**Core Implementation**
- Main: [`src/form_factors/wimp_nreft/wimp_nreft_form_factors.jl`](src/form_factors/wimp_nreft/wimp_nreft_form_factors.jl)
- Matching: [`src/form_factors/cevns/matching/`](src/form_factors/cevns/matching/)

**Data & Configuration**
- Nuclear data: [`src/data/nuclear_data.toml`](src/data/nuclear_data.toml)
- Hadronic data: [`src/data/hadronic_data.toml`](src/data/hadronic_data.toml)

**Tests**
- WIMP NREFT: [`test/test_wimp_nreft_proton_neutron.jl`](test/test_wimp_nreft_proton_neutron.jl)
- Integration: [`test/test_matching_layer_integration.jl`](test/test_matching_layer_integration.jl)

**Examples**
- Runnable examples: [`examples/wimp_nreft_response_matrices.jl`](examples/wimp_nreft_response_matrices.jl)

---

## 📚 Reference Material

### Physics References
- **Fitzpatrick et al. (1203.3542v3)**: NREFT operators and responses
- **Anand et al. (1308.6288)**: Response matrix construction
- **Hoferichter et al. (PhysRevD.102.074018)**: Shell-model calculations

All papers in `/refs/` directory.

### Code Documentation
Every public function in the WIMP NREFT module has:
- ✅ Comprehensive docstring
- ✅ Argument descriptions
- ✅ Return value documentation
- ✅ Usage examples
- ✅ Physical interpretation

---

## 🎯 Navigation by Audience

### For Physicists
1. Read: [WIMP_NREFT_PROTON_NEUTRON_COUPLING.md](WIMP_NREFT_PROTON_NEUTRON_COUPLING.md)
2. Read: [WIMP_NREFT_IMPLEMENTATION.md](WIMP_NREFT_IMPLEMENTATION.md)
3. Run: Examples in `/examples/`
4. Reference: Code docstrings

### For Statisticians/ML Practitioners
1. Read: [WIMP_NREFT_QUICKSTART.md](WIMP_NREFT_QUICKSTART.md)
2. Read: [IMPLEMENTATION_SUMMARY_COMPLETE.md](IMPLEMENTATION_SUMMARY_COMPLETE.md) (Examples section)
3. Focus on: Batch operations, vector API, AD support
4. Integrate with: Optimization/inference frameworks

### For Software Engineers
1. Read: [MATCHING_LAYER_ARCHITECTURE.md](MATCHING_LAYER_ARCHITECTURE.md)
2. Read: [`src/Nuclere.jl`](src/Nuclere.jl) main module
3. Read: Implementation files with docstrings
4. Extend: Add new matching prescriptions or operators

### For Package Developers
1. Read: [PROJECT_COMPLETION_SUMMARY.md](PROJECT_COMPLETION_SUMMARY.md)
2. Read: [FINAL_VERIFICATION_REPORT.md](FINAL_VERIFICATION_REPORT.md)
3. Review: Test suite
4. Plan: Future extensions

---

## 🔄 Document Relationships

```
README.md (Overview)
    ├─→ WIMP_NREFT_QUICKSTART.md (Quick start)
    ├─→ WIMP_NREFT_IMPLEMENTATION.md (Technical details)
    └─→ WIMP_NREFT_PROTON_NEUTRON_COUPLING.md (Physics background)

IMPLEMENTATION_SUMMARY_COMPLETE.md (Feature overview)
    ├─→ Usage examples (various frameworks)
    ├─→ Performance characteristics
    └─→ Future extensions

MATCHING_LAYER_ARCHITECTURE.md (Design)
    └─→ MATCHING_LAYER_INTEGRATION_COMPLETE.md (Integration)

FINAL_VERIFICATION_REPORT.md (Test results)
    └─→ Verification details

PROJECT_COMPLETION_SUMMARY.md (Project status)
    └─→ All features overview
```

---

## ✨ What You Should Know

### Documentation Quality
- ✅ Every API function documented with examples
- ✅ Physics explained clearly
- ✅ Integration pathways documented
- ✅ Test results verified
- ✅ Future extensions outlined

### Implementation Quality
- ✅ 21/21 tests passed
- ✅ Auto-differentiation compatible
- ✅ Production-ready code
- ✅ Comprehensive error handling
- ✅ Well-commented source

### User Experience
- ✅ Multiple entry points (quick start → deep dive)
- ✅ Examples for all use cases
- ✅ Clear API design
- ✅ Troubleshooting section
- ✅ Integration guides

---

## 🚀 Getting Started Flow

```
START HERE
    │
    └─→ WIMP_NREFT_QUICKSTART.md (5 min)
         ├─→ Run examples
         ├─→ Try basic API
         └─→ OPTIONAL: Read WIMP_NREFT_PROTON_NEUTRON_COUPLING.md (physics)
                  │
                  └─→ WIMP_NREFT_IMPLEMENTATION.md (details)

INTEGRATE WITH YOUR CODE
    │
    ├─→ Optimization? See: IMPLEMENTATION_SUMMARY_COMPLETE.md Example 2
    ├─→ Bayesian? See: IMPLEMENTATION_SUMMARY_COMPLETE.md Example 4
    ├─→ MC Scanning? See: IMPLEMENTATION_SUMMARY_COMPLETE.md Example 3
    └─→ ML Pipeline? See: IMPLEMENTATION_SUMMARY_COMPLETE.md

EXTEND THE CODE
    │
    ├─→ New matching prescription? See: MATCHING_LAYER_ARCHITECTURE.md
    ├─→ New nucleus? See: src/data/nuclear_data.toml
    ├─→ New operator? See: src/form_factors/wimp_nreft/
    └─→ Questions? Check: Code docstrings in src/

VERIFY EVERYTHING
    │
    └─→ FINAL_VERIFICATION_REPORT.md (21/21 tests ✅)
```

---

## 📞 Document Search Tips

**Find documentation about...**
- "Response matrices" → WIMP_NREFT_IMPLEMENTATION.md
- "Auto-differentiation" → IMPLEMENTATION_SUMMARY_COMPLETE.md
- "Optimization" → IMPLEMENTATION_SUMMARY_COMPLETE.md Example 2
- "Bayesian inference" → IMPLEMENTATION_SUMMARY_COMPLETE.md Example 4
- "Physics" → WIMP_NREFT_PROTON_NEUTRON_COUPLING.md
- "Architecture" → MATCHING_LAYER_ARCHITECTURE.md
- "Tests" → FINAL_VERIFICATION_REPORT.md
- "Getting started" → WIMP_NREFT_QUICKSTART.md

---

**Last Updated**: November 2024  
**Status**: ✅ Complete and Production-Ready  
**Total Documentation**: ~100 pages  
**Test Coverage**: 21/21 passed
