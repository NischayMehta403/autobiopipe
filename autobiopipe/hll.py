"""Compact HyperLogLog cardinality estimator for streaming duplication metrics."""

from __future__ import annotations

import hashlib
import math
from typing import Optional


class HyperLogLog:
    """Estimate distinct sequence counts in bounded memory.

    Keeps an exact set up to ``exact_limit`` unique items so small datasets
    report exact duplication rates, then transitions to HyperLogLog registers.
    """

    def __init__(self, precision: int = 12, exact_limit: int = 5_000) -> None:
        if not 4 <= precision <= 16:
            raise ValueError(f"precision must be between 4 and 16; got {precision}")
        if exact_limit < 0:
            raise ValueError(f"exact_limit must be non-negative; got {exact_limit}")

        self.precision = precision
        self.m = 1 << precision
        self.registers = bytearray(self.m)
        self._alpha = self._alpha_for(self.m)
        self._exact_limit = exact_limit
        self._exact_items: Optional[set[str]] = set() if exact_limit > 0 else None
        self.total_added = 0

    @staticmethod
    def _alpha_for(m: int) -> float:
        if m == 16:
            return 0.673
        if m == 32:
            return 0.697
        if m == 64:
            return 0.709
        return 0.7213 / (1.0 + 1.079 / m)

    def _hash64(self, value: str) -> int:
        digest = hashlib.blake2b(value.encode("ascii", errors="ignore"), digest_size=8).digest()
        return int.from_bytes(digest, byteorder="big", signed=False)

    def _update_register(self, value: str) -> None:
        h = self._hash64(value)
        index = h >> (64 - self.precision)
        rem_bits = 64 - self.precision
        remainder = h & ((1 << rem_bits) - 1)
        rho = (rem_bits - remainder.bit_length() + 1) if remainder else (rem_bits + 1)
        if rho > self.registers[index]:
            self.registers[index] = rho

    def add(self, value: str) -> None:
        """Record one sequence observation."""
        self.total_added += 1
        self._update_register(value)
        if self._exact_items is not None:
            self._exact_items.add(value)
            if len(self._exact_items) > self._exact_limit:
                self._exact_items = None

    def estimate_cardinality(self) -> int:
        """Return the estimated number of distinct items seen."""
        if self.total_added == 0:
            return 0
        if self._exact_items is not None:
            return len(self._exact_items)

        inv_sum = sum(2.0 ** (-reg) for reg in self.registers)
        raw_estimate = self._alpha * (self.m * self.m) / inv_sum
        zero_registers = self.registers.count(0)

        if raw_estimate <= 2.5 * self.m and zero_registers > 0:
            estimate = self.m * math.log(self.m / zero_registers)
        else:
            estimate = raw_estimate

        bounded = max(1, min(self.total_added, int(round(estimate))))
        return bounded

    def duplicate_fraction(self) -> float:
        """Return estimated duplicate fraction in the interval 0.0 to 1.0."""
        if self.total_added == 0:
            return 0.0
        unique = self.estimate_cardinality()
        return max(0.0, min(1.0, 1.0 - (unique / self.total_added)))
