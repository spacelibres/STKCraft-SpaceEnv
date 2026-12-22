// SPDX-License-Identifier: LGPL-3.0-or-later
// TRARA1/TRARA2 adapted from IRBEM-LIB AE8_AP8.f.
// Copyright 1987 D. Bilitza, 2007 S. Bourdarie.
// Rust adaptation copyright 2026 SpaceEnv contributors.
// This file is free software under GNU LGPL version 3 or (at your option)
// any later version, WITHOUT ANY WARRANTY, including MERCHANTABILITY or
// FITNESS FOR A PARTICULAR PURPOSE. See LICENCE-LGPL-3.0 in this directory.

use std::{error::Error, fmt};

/// Particle species and solar activity of the historical map.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Ae8Ap8Model {
    Ae8Min,
    Ae8Max,
    Ap8Min,
    Ap8Max,
}
impl Ae8Ap8Model {
    fn header(self) -> [i32; 7] {
        match self {
            Self::Ae8Min => [8, 4, 1964, 6400, 2100, 1024, 1024],
            Self::Ae8Max => [7, 4, 1970, 6400, 2100, 1024, 1024],
            Self::Ap8Min => [2, 4, 1964, 100, 2048, 2048, 1024],
            Self::Ap8Max => [2, 4, 1970, 100, 2048, 2048, 1024],
        }
    }
    fn l_limits(self) -> (f64, f64) {
        match self {
            Self::Ae8Min | Self::Ae8Max => (1.2, 12.0),
            _ => (1.0, 11.0),
        }
    }
}
/// A zero logarithm in the reference algorithm is a missing/clipped marker,
/// not a physical flux of zero or one particle per square centimetre per second.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum IntegralFlux {
    Available {
        flux_m2_s: f64,
        log10_flux_cm2_s: f64,
    },
    UnavailableOrBelowResolution,
}

/// Fixed +/-0.001 MeV historical central difference, not a directional flux.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DifferentialFlux {
    Available { flux_m2_s_mev: f64 },
    UnavailableOrBelowResolution,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Ae8Ap8Error {
    InvalidMap(&'static str),
    OutsideDomain(&'static str),
    NumericalFailure,
}
impl fmt::Display for Ae8Ap8Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidMap(s) => write!(f, "invalid AE-8/AP-8 map: {s}"),
            Self::OutsideDomain(s) => write!(f, "AE-8/AP-8 input outside domain: {s}"),
            Self::NumericalFailure => write!(f, "AE-8/AP-8 interpolation is not finite"),
        }
    }
}
impl Error for Ae8Ap8Error {}
/// Validated caller-supplied map. Evaluation has no file I/O or mutable state.
#[derive(Debug, Clone)]
pub struct Ae8Ap8Map {
    model: Ae8Ap8Model,
    map: Vec<i32>,
    blocks: Vec<(usize, usize)>,
    energies: Vec<f64>,
}
impl Ae8Ap8Map {
    /// Omnidirectional differential flux in m^-2 s^-1 MeV^-1.
    /// Both stencil endpoints must lie inside the actual quantized map and
    /// return available integral flux. No endpoint clamping or extrapolation.
    /// Native historical L and B/B0 must be supplied by the caller.
    pub fn differential_flux(
        &self,
        l: f64,
        b_over_b0: f64,
        energy_mev: f64,
    ) -> Result<DifferentialFlux, Ae8Ap8Error> {
        let low = energy_mev - 0.001;
        let high = energy_mev + 0.001;
        if !energy_mev.is_finite() || low == high {
            return Err(Ae8Ap8Error::OutsideDomain("differential energy stencil"));
        }
        let first = self.integral_flux(l, b_over_b0, low)?;
        let second = self.integral_flux(l, b_over_b0, high)?;
        match (first, second) {
            (
                IntegralFlux::Available { flux_m2_s: a, .. },
                IntegralFlux::Available { flux_m2_s: b, .. },
            ) => {
                let flux = (a - b) / 0.002;
                if !flux.is_finite() || flux < 0.0 {
                    return Err(Ae8Ap8Error::NumericalFailure);
                }
                Ok(DifferentialFlux::Available {
                    flux_m2_s_mev: flux,
                })
            }
            _ => Ok(DifferentialFlux::UnavailableOrBelowResolution),
        }
    }
    /// Parse NASA radbelt ASC: one ignored leading column, then I6 fields.
    /// Header identity must match the explicit model. Lengths, ordered energy
    /// and L nodes, bounding sentinel records, and zero tail are validated.
    pub fn parse_ascii(model: Ae8Ap8Model, text: &str) -> Result<Self, Ae8Ap8Error> {
        let bad = |s| Ae8Ap8Error::InvalidMap(s);
        let mut values = Vec::new();
        for line in text.lines() {
            if !line.is_ascii() || line.is_empty() {
                return Err(bad("non-ASCII or empty record"));
            }
            let payload = &line.as_bytes()[1..];
            if payload.len() % 6 != 0 {
                return Err(bad("incomplete I6 field"));
            }
            for chunk in payload.chunks(6) {
                let s = std::str::from_utf8(chunk)
                    .map_err(|_| bad("encoding"))?
                    .trim();
                values.push(s.parse::<i32>().map_err(|_| bad("invalid integer"))?);
            }
        }
        if values.len() < 9
            || values[..7] != model.header()
            || values[7] < 1
            || values[7] as usize != values.len() - 8
        {
            return Err(bad("header identity or length"));
        }
        let map = values.split_off(8);
        let mut blocks = Vec::new();
        let mut energies = Vec::new();
        let mut i = 0;
        while i < map.len() && map[i] != 0 {
            let n = usize::try_from(map[i]).map_err(|_| bad("energy block length"))?;
            let end = i
                .checked_add(n)
                .filter(|&e| e <= map.len())
                .ok_or_else(|| bad("truncated energy block"))?;
            if n < 8 || map[i + 1] <= 0 {
                return Err(bad("energy block"));
            }
            let e = f64::from(map[i + 1]) / f64::from(model.header()[3]);
            if energies.last().is_some_and(|&last| e <= last) {
                return Err(bad("energy order"));
            }
            let mut j = i + 2;
            let mut previous = -1;
            let mut count = 0;
            while j < end {
                let len = usize::try_from(map[j]).map_err(|_| bad("L record length"))?;
                if len < 3 || len > end - j {
                    return Err(bad("truncated L record"));
                }
                let l = map[j + 1];
                // The distributed AE8MIN 4.99984375 MeV block has an original
                // empty 5647 L record before empty 5040/5250/5460 records.
                // Preserve this exact historical sequence; never sort the map.
                let legacy_empty_reversal = model == Ae8Ap8Model::Ae8Min
                    && map[i + 1] == 31999
                    && count == 2
                    && previous == 5647
                    && map[j..j + len] == [3, 5040, 0]
                    && map[j - 3..j] == [3, 5647, 0];
                if (l <= previous && !legacy_empty_reversal)
                    || map[j + 2] < 0
                    || (len == 3 && map[j + 2] != 0)
                    || map[j + 3..j + len].iter().any(|&v| v < 0)
                    || (len > 3 && map[j + 3] == 0)
                {
                    return Err(bad("L order or flux contour"));
                }
                if count == 0 && map[j..j + len] != [3, 0, 0] {
                    return Err(bad("lower L sentinel"));
                }
                if j + len == end && map[j..j + len] != [3, 32767, 0] {
                    return Err(bad("upper L sentinel"));
                }
                previous = l;
                count += 1;
                j += len;
            }
            if count < 2 {
                return Err(bad("missing L records"));
            }
            blocks.push((i + 2, end));
            energies.push(e);
            i = end;
        }
        if blocks.len() < 2 || i == map.len() || map[i..].iter().any(|&v| v != 0) {
            return Err(bad("missing or invalid zero terminator"));
        }
        Ok(Self {
            model,
            map,
            blocks,
            energies,
        })
    }
    pub fn model(&self) -> Ae8Ap8Model {
        self.model
    }
    /// Actual quantized map energies, in MeV (electron endpoint is 6.99984375).
    pub fn energy_nodes_mev(&self) -> &[f64] {
        &self.energies
    }
    /// Omnidirectional integral flux above energy_mev, in m^-2 s^-1.
    /// L and B/B0 must be native historical map coordinates; this function
    /// does not derive them from a modern magnetic field or geographic point.
    pub fn integral_flux(
        &self,
        l: f64,
        b_over_b0: f64,
        energy_mev: f64,
    ) -> Result<IntegralFlux, Ae8Ap8Error> {
        let (lo, hi) = self.model.l_limits();
        if !l.is_finite() || !(lo..=hi).contains(&l) {
            return Err(Ae8Ap8Error::OutsideDomain("L"));
        }
        if !b_over_b0.is_finite() || !(1.0..=1000.0).contains(&b_over_b0) {
            return Err(Ae8Ap8Error::OutsideDomain("B/B0"));
        }
        if !energy_mev.is_finite()
            || !(self.energies[0]..=*self.energies.last().unwrap()).contains(&energy_mev)
        {
            return Err(Ae8Ap8Error::OutsideDomain("energy MeV"));
        }
        let h = self.model.header();
        let nl = (l * f64::from(h[4])) as i32;
        let nb = ((b_over_b0 - 1.0) * f64::from(h[5])) as i32;
        let upper = self.energies.partition_point(|&e| e < energy_mev).max(1);
        let lower = upper - 1;
        let flux = |idx: usize| {
            let (start, end) = self.blocks[idx];
            trara2(&self.map[start..end], nl, nb, f64::from(h[6] / h[1])) / f64::from(h[6])
        };
        let (e1, e2) = (self.energies[lower], self.energies[upper]);
        let (f1, f2) = (flux(lower), flux(upper));
        if !f1.is_finite() || !f2.is_finite() {
            return Err(Ae8Ap8Error::NumericalFailure);
        }
        let mut f = f1 + (f2 - f1) * (energy_mev - e1) / (e2 - e1);
        if f2 <= 0.0 && lower > 0 {
            let e0 = self.energies[lower - 1];
            let f0 = flux(lower - 1);
            if !f0.is_finite() {
                return Err(Ae8Ap8Error::NumericalFailure);
            }
            f = f.min(f0 + (f1 - f0) * (energy_mev - e0) / (e1 - e0));
        }
        if !f.is_finite() {
            return Err(Ae8Ap8Error::NumericalFailure);
        }
        if f <= 0.0 {
            return Ok(IntegralFlux::UnavailableOrBelowResolution);
        }
        let si = 10_f64.powf(f) * 1e4;
        if !si.is_finite() || si <= 0.0 {
            return Err(Ae8Ap8Error::NumericalFailure);
        }
        Ok(IntegralFlux::Available {
            flux_m2_s: si,
            log10_flux_cm2_s: f,
        })
    }
}

// Direct double-precision TRARA2 translation. Numbered states correspond to
// the original Fortran labels, retaining its contour intersections and rounding.
// Indices i1/i2 are zero-based records; j1/j2 retain Fortran's one-based offsets.
#[allow(clippy::many_single_char_names)]
fn trara2(map: &[i32], il: i32, ib: i32, step: f64) -> f64 {
    let (mut i1, mut i2) = (0, 0);
    let mut l1 = 0;
    while map[i2 + 1] <= il {
        i1 = i2;
        l1 = map[i2] as usize;
        i2 += l1;
    }
    let mut l2 = map[i2] as usize;
    if l1 < 4 && l2 < 4 {
        return 0.0;
    }
    let mut state = if map[i2 + 2] > map[i1 + 2] { 10 } else { 5 };
    let mut itime = 0;
    let (mut j1, mut j2) = (0, 0);
    let (mut inc1, mut inc2) = (0.0, 0.0);
    let (mut dfl, mut log1, mut log2, mut b1, mut b2) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let (mut sl1, mut sl2, mut bj1, mut bm, mut logm) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let (mut b, mut log) = (0.0, 0.0);
    let nb = f64::from(ib);
    loop {
        if [dfl, log1, log2, b1, b2, sl1, sl2, bj1, bm, logm, b, log]
            .iter()
            .any(|v: &f64| !v.is_finite())
        {
            return f64::NAN;
        }
        match state {
            5 => {
                std::mem::swap(&mut i1, &mut i2);
                std::mem::swap(&mut l1, &mut l2);
                state = 10;
            }
            10 => {
                dfl =
                    (f64::from(il) - f64::from(map[i1 + 1])) / f64::from(map[i2 + 1] - map[i1 + 1]);
                log1 = f64::from(map[i1 + 2]);
                log2 = f64::from(map[i2 + 2]);
                b1 = 0.0;
                b2 = 0.0;
                if l1 < 4 {
                    state = 32;
                    continue;
                }
                state = 0;
                for j in 4..=l2 {
                    j2 = j;
                    inc2 = f64::from(map[i2 + j - 1]);
                    if b2 + inc2 > nb {
                        state = 23;
                        break;
                    }
                    b2 += inc2;
                    log2 -= step;
                }
                if state == 0 {
                    itime += 1;
                    if itime == 1 {
                        state = 5;
                    } else {
                        return 0.0;
                    }
                }
            }
            23 => {
                if itime == 1 {
                    state = 30;
                    continue;
                }
                if j2 == 4 {
                    state = 28;
                    continue;
                }
                sl2 = log2 / b2;
                let mut found = false;
                for j in 4..=l1 {
                    j1 = j;
                    inc1 = f64::from(map[i1 + j - 1]);
                    b1 += inc1;
                    log1 -= step;
                    bj1 = ((log1 / step) * inc1 + b1) / ((inc1 / step) * sl2 + 1.0);
                    if bj1 <= b1 {
                        found = true;
                        break;
                    }
                }
                if !found && bj1 <= b2 {
                    return 0.0;
                }
                if bj1 <= b2 {
                    state = 29;
                } else {
                    b1 = 0.0;
                    state = 30;
                }
            }
            30 => {
                b2 = 0.0;
                state = 32;
            }
            32 => {
                j2 = 4;
                inc2 = f64::from(map[i2 + j2 - 1]);
                log2 = f64::from(map[i2 + 2]);
                log1 = f64::from(map[i1 + 2]);
                state = 28;
            }
            28 => {
                logm = log1 + (log2 - log1) * dfl;
                bm = 0.0;
                b2 += inc2;
                log2 -= step;
                sl2 = log2 / b2;
                if l1 < 4 {
                    inc1 = 0.0;
                    sl1 = -900000.0;
                    state = 20;
                    continue;
                }
                j1 = 4;
                inc1 = f64::from(map[i1 + j1 - 1]);
                b1 += inc1;
                log1 -= step;
                sl1 = log1 / b1;
                state = 15;
            }
            29 => {
                bm = bj1 + (b2 - bj1) * dfl;
                logm = bm * sl2;
                log2 -= step;
                b2 += inc2;
                sl1 = log1 / b1;
                sl2 = log2 / b2;
                state = 15;
            }
            15 => {
                if sl1 < sl2 {
                    state = 20;
                    continue;
                }
                let bj2 = ((log2 / step) * inc2 + b2) / ((inc2 / step) * sl1 + 1.0);
                b = b1 + (bj2 - b1) * dfl;
                log = b * sl1;
                if b >= nb {
                    state = 60;
                    continue;
                }
                if !b.is_finite() || !log.is_finite() {
                    return f64::NAN;
                }
                bm = b;
                logm = log;
                if j1 >= l1 {
                    return 0.0;
                }
                j1 += 1;
                inc1 = f64::from(map[i1 + j1 - 1]);
                log1 -= step;
                b1 += inc1;
                sl1 = log1 / b1;
            }
            20 => {
                bj1 = ((log1 / step) * inc1 + b1) / ((inc1 / step) * sl2 + 1.0);
                b = bj1 + (b2 - bj1) * dfl;
                log = b * sl2;
                if b >= nb {
                    state = 60;
                    continue;
                }
                if !b.is_finite() || !log.is_finite() {
                    return f64::NAN;
                }
                bm = b;
                logm = log;
                if j2 >= l2 {
                    return 0.0;
                }
                j2 += 1;
                inc2 = f64::from(map[i2 + j2 - 1]);
                log2 -= step;
                b2 += inc2;
                sl2 = log2 / b2;
                state = 15;
            }
            60 => {
                if b < bm + 1e-10 {
                    return 0.0;
                }
                let result = logm + (log - logm) * ((nb - bm) / (b - bm));
                return if result.is_finite() {
                    result.max(0.0)
                } else {
                    f64::NAN
                };
            }
            _ => unreachable!(),
        }
    }
}
