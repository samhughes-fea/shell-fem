"""Verification: exact through-thickness stress benchmarks and the solver benchmark runner."""

from shell_fem.verification.benchmark_stress import (
    DistributionErrorStatistics,
    StressDistributionVerifier,
    ThicknessProfile,
)

__all__ = [
    "DistributionErrorStatistics",
    "StressDistributionVerifier",
    "ThicknessProfile",
]
