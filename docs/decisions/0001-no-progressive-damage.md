# 0001. No progressive damage or degradation models

*Decided by the maintainer on 2026-12-03, for every repository of the suite
([laminate-constitutive-model decision 0003](https://github.com/samhughes-fea/laminate-constitutive-model/blob/main/docs/decisions/0003-no-progressive-damage.md)).*

**Decision.** shell-fem keeps no progressive damage or stiffness degradation model.
`DamageState`, `DegradationStrategy`, `SmearedCrackDegradation`,
`ProgressiveDamageAnalysis`, `ProgressiveDamageResult` and `DamageStepRecord` were
removed in 0.3.0 without a deprecation cycle.

**Why.** Degradation models need their own theory, calibration data and validation,
and no package in the suite used them. Skipping the deprecation cycle was the
maintainer's exception to the
[API stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md)
rule, because nothing depended on the names.

**Follows.** Analyses stay linear elastic up to first-ply failure. The failure
criteria report an exposure and a mode; what to do with them is the caller's choice.
The removal is listed in [Currently deprecated](https://github.com/samhughes-fea/shell-fem/blob/main/docs/conventions/DEPRECATED.md) and in
the changelog.
