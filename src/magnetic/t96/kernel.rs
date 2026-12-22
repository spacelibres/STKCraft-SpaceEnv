// SPDX-License-Identifier: MIT
// T96 model by Nikolai Tsyganenko, June 22, 1996.
// Adapted from the MIT geopack port, Copyright (c) 2018 Sheng Tian.
// Rust adaptation Copyright (c) 2026 SpaceEnv contributors.
// See LICENSE-MIT. Pinned upstream identity and conventions: docs/MODELS.md.
// Expression order and fitted coefficients follow upstream. Each evaluation
// owns its work state; no shared COMMON/global variables or interpreter.
#![allow(unused_assignments, unused_mut, unused_variables, unused_parens)]
#![allow(
    clippy::assign_op_pattern,
    clippy::too_many_arguments,
    clippy::needless_return,
    clippy::approx_constant
)]

pub(super) fn evaluate(parameters: [f64; 4], tilt: f64, position: [f64; 3]) -> [f64; 3] {
    let (x, y, z) =
        WorkState::default().t96(&parameters, tilt, position[0], position[1], position[2]);
    [x, y, z]
}

struct WorkState {
    cpss: f64,
    d: f64,
    ddzetadx: f64,
    ddzetady: f64,
    ddzetadz: f64,
    dipx: f64,
    dipy: f64,
    dpsrr: f64,
    dr: f64,
    dx: f64,
    dxsx: f64,
    dxsy: f64,
    dxsz: f64,
    dzetas: f64,
    dzsx: f64,
    dzsy: f64,
    dzsz: f64,
    radius: [f64; 2],
    rh: f64,
    rps: f64,
    scalein: f64,
    scaleout: f64,
    spss: f64,
    tilt: f64,
    warp: f64,
    xcentre: [f64; 2],
    xs: f64,
    xx1: [f64; 12],
    xx2: [f64; 14],
    yy1: [f64; 12],
    yy2: [f64; 14],
    zs: f64,
    zsww: f64,
    zz2: [f64; 14],
}

impl Default for WorkState {
    fn default() -> Self {
        Self {
            cpss: f64::NAN,
            d: f64::NAN,
            ddzetadx: f64::NAN,
            ddzetady: f64::NAN,
            ddzetadz: f64::NAN,
            dipx: f64::NAN,
            dipy: f64::NAN,
            dpsrr: f64::NAN,
            dr: f64::NAN,
            dx: f64::NAN,
            dxsx: f64::NAN,
            dxsy: f64::NAN,
            dxsz: f64::NAN,
            dzetas: f64::NAN,
            dzsx: f64::NAN,
            dzsy: f64::NAN,
            dzsz: f64::NAN,
            radius: [f64::NAN; 2],
            rh: f64::NAN,
            rps: f64::NAN,
            scalein: f64::NAN,
            scaleout: f64::NAN,
            spss: f64::NAN,
            tilt: f64::NAN,
            warp: f64::NAN,
            xcentre: [f64::NAN; 2],
            xs: f64::NAN,
            xx1: [f64::NAN; 12],
            xx2: [f64::NAN; 14],
            yy1: [f64::NAN; 12],
            yy2: [f64::NAN; 14],
            zs: f64::NAN,
            zsww: f64::NAN,
            zz2: [f64::NAN; 14],
        }
    }
}

impl WorkState {
    fn t96(
        &mut self,
        mut parmod: &[f64],
        mut ps: f64,
        mut x: f64,
        mut y: f64,
        mut z: f64,
    ) -> (f64, f64, f64) {
        let mut a: [f64; 9] = [f64::NAN; 9];
        let mut am: f64 = f64::NAN;
        let mut am0: f64 = f64::NAN;
        let mut aro: f64 = f64::NAN;
        let mut asq: f64 = f64::NAN;
        let mut axx0: f64 = f64::NAN;
        let mut b1ampl: f64 = f64::NAN;
        let mut b2ampl: f64 = f64::NAN;
        let mut bt: f64 = f64::NAN;
        let mut bx: f64 = f64::NAN;
        let mut bxrc: f64 = f64::NAN;
        let mut bxt2: f64 = f64::NAN;
        let mut bxt3: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut byimf: f64 = f64::NAN;
        let mut byrc: f64 = f64::NAN;
        let mut byt2: f64 = f64::NAN;
        let mut byt3: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut bzimf: f64 = f64::NAN;
        let mut bzrc: f64 = f64::NAN;
        let mut bzt2: f64 = f64::NAN;
        let mut bzt3: f64 = f64::NAN;
        let mut cfx: f64 = f64::NAN;
        let mut cfy: f64 = f64::NAN;
        let mut cfz: f64 = f64::NAN;
        let mut ct: f64 = f64::NAN;
        let mut delimfx: f64 = f64::NAN;
        let mut delimfy: f64 = f64::NAN;
        let mut depr: f64 = f64::NAN;
        let mut dsig: f64 = f64::NAN;
        let mut dst: f64 = f64::NAN;
        let mut eps: f64 = f64::NAN;
        let mut eps10: f64 = f64::NAN;
        let mut facteps: f64 = f64::NAN;
        let mut factimf: f64 = f64::NAN;
        let mut factpd: f64 = f64::NAN;
        let mut fext: f64 = f64::NAN;
        let mut fint: f64 = f64::NAN;
        let mut fx: f64 = f64::NAN;
        let mut fy: f64 = f64::NAN;
        let mut fz: f64 = f64::NAN;
        let mut oimfx: f64 = f64::NAN;
        let mut oimfy: f64 = f64::NAN;
        let mut oimfz: f64 = f64::NAN;
        let mut pdyn: f64 = f64::NAN;
        let mut pdyn0: f64 = f64::NAN;
        let mut pps: f64 = f64::NAN;
        let mut qx: f64 = f64::NAN;
        let mut qy: f64 = f64::NAN;
        let mut qz: f64 = f64::NAN;
        let mut r1x: f64 = f64::NAN;
        let mut r1y: f64 = f64::NAN;
        let mut r1z: f64 = f64::NAN;
        let mut r2x: f64 = f64::NAN;
        let mut r2y: f64 = f64::NAN;
        let mut r2z: f64 = f64::NAN;
        let mut rcampl: f64 = f64::NAN;
        let mut reconn: f64 = f64::NAN;
        let mut rho2: f64 = f64::NAN;
        let mut rimfampl: f64 = f64::NAN;
        let mut rimfx: f64 = f64::NAN;
        let mut rimfy: f64 = f64::NAN;
        let mut rimfys: f64 = f64::NAN;
        let mut rimfz: f64 = f64::NAN;
        let mut rimfzs: f64 = f64::NAN;
        let mut s0: f64 = f64::NAN;
        let mut sigma: f64 = f64::NAN;
        let mut sps: f64 = f64::NAN;
        let mut st: f64 = f64::NAN;
        let mut tampl2: f64 = f64::NAN;
        let mut tampl3: f64 = f64::NAN;
        let mut theta: f64 = f64::NAN;
        let mut x0: f64 = f64::NAN;
        let mut x00: f64 = f64::NAN;
        let mut xappa: f64 = f64::NAN;
        let mut xappa3: f64 = f64::NAN;
        let mut xmxm: f64 = f64::NAN;
        let mut xx: f64 = f64::NAN;
        let mut ys: f64 = f64::NAN;
        let mut yy: f64 = f64::NAN;
        let mut zs: f64 = f64::NAN;
        let mut zz: f64 = f64::NAN;
        let unpack_1 = (2.0, 3630.7);
        pdyn0 = unpack_1.0;
        eps10 = unpack_1.1;
        a = [
            1.162, 22.344, 18.5, 2.602, 6.903, 5.287, 0.579, 0.4462, 0.785,
        ];
        let unpack_2 = (70.0, 1.08, 5.48, 0.005);
        am0 = unpack_2.0;
        s0 = unpack_2.1;
        x00 = unpack_2.2;
        dsig = unpack_2.3;
        let unpack_3 = (20.0, 10.0);
        delimfx = unpack_3.0;
        delimfy = unpack_3.1;
        let unpack_4 = [parmod[0], parmod[1], parmod[2], parmod[3]];
        pdyn = unpack_4[0];
        dst = unpack_4[1];
        byimf = unpack_4[2];
        bzimf = unpack_4[3];
        sps = (ps).sin();
        depr = ((0.8 * dst) - (13.0 * (pdyn).sqrt()));
        bt = ((byimf).powf(2.0) + (bzimf).powf(2.0)).sqrt();
        if ((byimf == 0.0) && (bzimf == 0.0)) {
            theta = 0.0;
        } else {
            theta = (byimf).atan2(bzimf);
            if (theta < 0.0) {
                theta += (2.0 * std::f64::consts::PI);
            }
        }
        ct = (theta).cos();
        st = (theta).sin();
        eps = (((718.5 * (pdyn).sqrt()) * bt) * (theta / 2.0).sin());
        facteps = ((eps / eps10) - 1.0);
        factpd = ((pdyn / pdyn0).sqrt() - 1.0);
        rcampl = ((-a[(0.0) as usize]) * depr);
        tampl2 =
            ((a[(1.0) as usize] + (a[(2.0) as usize] * factpd)) + (a[(3.0) as usize] * facteps));
        tampl3 = (a[(4.0) as usize] + (a[(5.0) as usize] * factpd));
        b1ampl = (a[(6.0) as usize] + (a[(7.0) as usize] * facteps));
        b2ampl = (20.0 * b1ampl);
        reconn = a[(8.0) as usize];
        xappa = (pdyn / pdyn0).powf(0.14);
        xappa3 = (xappa).powf(3.0);
        ys = ((y * ct) - (z * st));
        zs = ((z * ct) + (y * st));
        factimf = ((x / delimfx) - (ys / delimfy).powf(2.0)).exp();
        oimfx = 0.0;
        oimfy = ((reconn * byimf) * factimf);
        oimfz = ((reconn * bzimf) * factimf);
        rimfampl = (reconn * bt);
        pps = ps;
        xx = (x * xappa);
        yy = (y * xappa);
        zz = (z * xappa);
        x0 = (x00 / xappa);
        am = (am0 / xappa);
        rho2 = ((y).powf(2.0) + (z).powf(2.0));
        asq = (am).powf(2.0);
        xmxm = ((am + x) - x0);
        if (xmxm < 0.0) {
            xmxm = 0.0;
        }
        axx0 = (xmxm).powf(2.0);
        aro = (asq + rho2);
        sigma = (((aro + axx0) + ((aro + axx0).powf(2.0) - ((4.0 * asq) * axx0)).sqrt())
            / (2.0 * asq))
            .sqrt();
        if (sigma < (s0 + dsig)) {
            let unpack_5 = self.dipshld(pps, xx, yy, zz);
            cfx = unpack_5.0;
            cfy = unpack_5.1;
            cfz = unpack_5.2;
            let unpack_6 = self.tailrc96(sps, xx, yy, zz);
            bxrc = unpack_6.0;
            byrc = unpack_6.1;
            bzrc = unpack_6.2;
            bxt2 = unpack_6.3;
            byt2 = unpack_6.4;
            bzt2 = unpack_6.5;
            bxt3 = unpack_6.6;
            byt3 = unpack_6.7;
            bzt3 = unpack_6.8;
            let unpack_7 = self.birk1tot_02(pps, xx, yy, zz);
            r1x = unpack_7.0;
            r1y = unpack_7.1;
            r1z = unpack_7.2;
            let unpack_8 = self.birk2tot_02(pps, xx, yy, zz);
            r2x = unpack_8.0;
            r2y = unpack_8.1;
            r2z = unpack_8.2;
            let unpack_9 = self.intercon(xx, (ys * xappa), (zs * xappa));
            rimfx = unpack_9.0;
            rimfys = unpack_9.1;
            rimfzs = unpack_9.2;
            rimfy = ((rimfys * ct) + (rimfzs * st));
            rimfz = ((rimfzs * ct) - (rimfys * st));
            fx = (((((((cfx * xappa3) + (rcampl * bxrc)) + (tampl2 * bxt2)) + (tampl3 * bxt3))
                + (b1ampl * r1x))
                + (b2ampl * r2x))
                + (rimfampl * rimfx));
            fy = (((((((cfy * xappa3) + (rcampl * byrc)) + (tampl2 * byt2)) + (tampl3 * byt3))
                + (b1ampl * r1y))
                + (b2ampl * r2y))
                + (rimfampl * rimfy));
            fz = (((((((cfz * xappa3) + (rcampl * bzrc)) + (tampl2 * bzt2)) + (tampl3 * bzt3))
                + (b1ampl * r1z))
                + (b2ampl * r2z))
                + (rimfampl * rimfz));
            if (sigma < (s0 - dsig)) {
                let unpack_10 = (fx, fy, fz);
                bx = unpack_10.0;
                by = unpack_10.1;
                bz = unpack_10.2;
            } else {
                fint = (0.5 * (1.0 - ((sigma - s0) / dsig)));
                fext = (0.5 * (1.0 + ((sigma - s0) / dsig)));
                let unpack_11 = self.dipole(ps, x, y, z);
                qx = unpack_11.0;
                qy = unpack_11.1;
                qz = unpack_11.2;
                bx = ((((fx + qx) * fint) + (oimfx * fext)) - qx);
                by = ((((fy + qy) * fint) + (oimfy * fext)) - qy);
                bz = ((((fz + qz) * fint) + (oimfz * fext)) - qz);
            }
        } else {
            let unpack_12 = self.dipole(ps, x, y, z);
            qx = unpack_12.0;
            qy = unpack_12.1;
            qz = unpack_12.2;
            bx = (oimfx - qx);
            by = (oimfy - qy);
            bz = (oimfz - qz);
        }
        return (bx, by, bz);
    }

    fn dipshld(&mut self, mut ps: f64, mut x: f64, mut y: f64, mut z: f64) -> (f64, f64, f64) {
        let mut a1: [f64; 12] = [f64::NAN; 12];
        let mut a2: [f64; 12] = [f64::NAN; 12];
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut cps: f64 = f64::NAN;
        let mut fx: f64 = f64::NAN;
        let mut fy: f64 = f64::NAN;
        let mut fz: f64 = f64::NAN;
        let mut hx: f64 = f64::NAN;
        let mut hy: f64 = f64::NAN;
        let mut hz: f64 = f64::NAN;
        let mut sps: f64 = f64::NAN;
        cps = (ps).cos();
        sps = (ps).sin();
        a1 = [
            0.24777,
            (-27.003),
            (-0.46815),
            7.0637,
            (-1.5918),
            (-0.090317),
            57.522,
            13.757,
            2.01,
            10.458,
            4.5798,
            2.1695,
        ];
        a2 = [
            (-0.65385),
            (-18.061),
            (-0.40457),
            (-5.0995),
            1.2846,
            0.078231,
            39.592,
            13.291,
            1.997,
            10.062,
            4.514,
            2.1558,
        ];
        let unpack_1 = self.cylharm(&a1, x, y, z);
        hx = unpack_1.0;
        hy = unpack_1.1;
        hz = unpack_1.2;
        let unpack_2 = self.cylhar1(&a2, x, y, z);
        fx = unpack_2.0;
        fy = unpack_2.1;
        fz = unpack_2.2;
        bx = ((hx * cps) + (fx * sps));
        by = ((hy * cps) + (fy * sps));
        bz = ((hz * cps) + (fz * sps));
        return (bx, by, bz);
    }

    fn cylharm(&mut self, mut a: &[f64], mut x: f64, mut y: f64, mut z: f64) -> (f64, f64, f64) {
        let mut bphi: f64 = f64::NAN;
        let mut brho: f64 = f64::NAN;
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut cosfi: f64 = f64::NAN;
        let mut dzeta: f64 = f64::NAN;
        let mut i: f64 = f64::NAN;
        let mut rho: f64 = f64::NAN;
        let mut si2co2: f64 = f64::NAN;
        let mut sinfi: f64 = f64::NAN;
        let mut sinfi2: f64 = f64::NAN;
        let mut xexp: f64 = f64::NAN;
        let mut xj0: f64 = f64::NAN;
        let mut xj1: f64 = f64::NAN;
        let mut xksi: f64 = f64::NAN;
        rho = ((y).powf(2.0) + (z).powf(2.0)).sqrt();
        if (rho < 1e-08) {
            sinfi = 1.0;
            cosfi = 0.0;
            rho = 1e-08;
        } else {
            sinfi = (z / rho);
            cosfi = (y / rho);
        }
        sinfi2 = (sinfi).powf(2.0);
        si2co2 = (sinfi2 - (cosfi).powf(2.0));
        let unpack_1 = [0.0; 3];
        bx = unpack_1[0];
        by = unpack_1[1];
        bz = unpack_1[2];
        for i_index in 0..(3.0) as usize {
            i = i_index as f64;
            dzeta = (rho / a[(i + 6.0) as usize]);
            xksi = (x / a[(i + 6.0) as usize]);
            xj0 = libm::j0(dzeta);
            xj1 = libm::j1(dzeta);
            xexp = (xksi).exp();
            bx = (bx - (((a[(i) as usize] * xj1) * xexp) * sinfi));
            by = (by
                + ((((a[(i) as usize] * (((2.0 * xj1) / dzeta) - xj0)) * xexp) * sinfi) * cosfi));
            bz = (bz + ((a[(i) as usize] * (((xj1 / dzeta) * si2co2) - (xj0 * sinfi2))) * xexp));
        }
        for i_index in (3.0) as usize..(6.0) as usize {
            i = i_index as f64;
            dzeta = (rho / a[(i + 6.0) as usize]);
            xksi = (x / a[(i + 6.0) as usize]);
            xj0 = libm::j0(dzeta);
            xj1 = libm::j1(dzeta);
            xexp = (xksi).exp();
            brho = ((((xksi * xj0) - (((((dzeta).powf(2.0) + xksi) - 1.0) * xj1) / dzeta)) * xexp)
                * sinfi);
            bphi = (((xj0 + ((xj1 / dzeta) * (xksi - 1.0))) * xexp) * cosfi);
            bx = (bx + (((a[(i) as usize] * ((dzeta * xj0) + (xksi * xj1))) * xexp) * sinfi));
            by = (by + (a[(i) as usize] * ((brho * cosfi) - (bphi * sinfi))));
            bz = (bz + (a[(i) as usize] * ((brho * sinfi) + (bphi * cosfi))));
        }
        return (bx, by, bz);
    }

    fn cylhar1(&mut self, mut a: &[f64], mut x: f64, mut y: f64, mut z: f64) -> (f64, f64, f64) {
        let mut brho: f64 = f64::NAN;
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut cosfi: f64 = f64::NAN;
        let mut dzeta: f64 = f64::NAN;
        let mut i: f64 = f64::NAN;
        let mut rho: f64 = f64::NAN;
        let mut sinfi: f64 = f64::NAN;
        let mut xexp: f64 = f64::NAN;
        let mut xj0: f64 = f64::NAN;
        let mut xj1: f64 = f64::NAN;
        let mut xksi: f64 = f64::NAN;
        rho = ((y).powf(2.0) + (z).powf(2.0)).sqrt();
        if (rho < 1e-08) {
            sinfi = 1.0;
            cosfi = 0.0;
            rho = 1e-08;
        } else {
            sinfi = (z / rho);
            cosfi = (y / rho);
        }
        let unpack_1 = [0.0; 3];
        bx = unpack_1[0];
        by = unpack_1[1];
        bz = unpack_1[2];
        for i_index in 0..(3.0) as usize {
            i = i_index as f64;
            dzeta = (rho / a[(i + 6.0) as usize]);
            xksi = (x / a[(i + 6.0) as usize]);
            xj0 = libm::j0(dzeta);
            xj1 = libm::j1(dzeta);
            xexp = (xksi).exp();
            brho = (xj1 * xexp);
            bx = (bx - ((a[(i) as usize] * xj0) * xexp));
            by = (by + ((a[(i) as usize] * brho) * cosfi));
            bz = (bz + ((a[(i) as usize] * brho) * sinfi));
        }
        for i_index in (3.0) as usize..(6.0) as usize {
            i = i_index as f64;
            dzeta = (rho / a[(i + 6.0) as usize]);
            xksi = (x / a[(i + 6.0) as usize]);
            xj0 = libm::j0(dzeta);
            xj1 = libm::j1(dzeta);
            xexp = (xksi).exp();
            brho = (((dzeta * xj0) + (xksi * xj1)) * xexp);
            bx = (bx + ((a[(i) as usize] * ((dzeta * xj1) - (xj0 * (xksi + 1.0)))) * xexp));
            by = (by + ((a[(i) as usize] * brho) * cosfi));
            bz = (bz + ((a[(i) as usize] * brho) * sinfi));
        }
        return (bx, by, bz);
    }

    fn tailrc96(
        &mut self,
        mut sps: f64,
        mut x: f64,
        mut y: f64,
        mut z: f64,
    ) -> (f64, f64, f64, f64, f64, f64, f64, f64, f64) {
        let mut arc: [f64; 48] = [f64::NAN; 48];
        let mut atail2: [f64; 48] = [f64::NAN; 48];
        let mut atail3: [f64; 48] = [f64::NAN; 48];
        let mut bxrc: f64 = f64::NAN;
        let mut bxt2: f64 = f64::NAN;
        let mut bxt3: f64 = f64::NAN;
        let mut byrc: f64 = f64::NAN;
        let mut byt2: f64 = f64::NAN;
        let mut byt3: f64 = f64::NAN;
        let mut bzrc: f64 = f64::NAN;
        let mut bzt2: f64 = f64::NAN;
        let mut bzt3: f64 = f64::NAN;
        let mut c: f64 = f64::NAN;
        let mut c1: f64 = f64::NAN;
        let mut c11: f64 = f64::NAN;
        let mut c12: f64 = f64::NAN;
        let mut cs: f64 = f64::NAN;
        let mut d0: f64 = f64::NAN;
        let mut dddy: f64 = f64::NAN;
        let mut deltady: f64 = f64::NAN;
        let mut dr: f64 = f64::NAN;
        let mut dr2: f64 = f64::NAN;
        let mut g: f64 = f64::NAN;
        let mut hx: f64 = f64::NAN;
        let mut hy: f64 = f64::NAN;
        let mut hz: f64 = f64::NAN;
        let mut r: f64 = f64::NAN;
        let mut rh: f64 = f64::NAN;
        let mut spsc1: f64 = f64::NAN;
        let mut sq1: f64 = f64::NAN;
        let mut sq2: f64 = f64::NAN;
        let mut w: f64 = f64::NAN;
        let mut wfac: f64 = f64::NAN;
        let mut ws: f64 = f64::NAN;
        let mut wx: f64 = f64::NAN;
        let mut wy: f64 = f64::NAN;
        let mut wz: f64 = f64::NAN;
        arc = [
            (-3.087699646),
            3.516259114,
            18.81380577,
            (-13.95772338),
            (-5.497076303),
            0.1712890838,
            2.392629189,
            (-2.728020808),
            (-14.79349936),
            11.08738083,
            4.388174084,
            0.02492163197,
            0.7030375685,
            (-0.7966023165),
            (-3.835041334),
            2.642228681,
            (-0.2405352424),
            (-0.7297705678),
            (-0.3680255045),
            0.1333685557,
            2.795140897,
            (-1.078379954),
            0.801402863,
            0.1245825565,
            0.6149982835,
            (-0.2207267314),
            (-4.424578723),
            1.730471572,
            (-1.716313926),
            (-0.2306302941),
            (-0.2450342688),
            0.08617173961,
            1.54697858,
            (-0.6569391113),
            (-0.6537525353),
            0.2079417515,
            12.75434981,
            11.37659788,
            636.4346279,
            1.752483754,
            3.604231143,
            12.83078674,
            7.412066636,
            9.434625736,
            676.7557193,
            1.701162737,
            3.580307144,
            14.64298662,
        ];
        atail2 = [
            0.8747515218,
            (-0.9116821411),
            2.209365387,
            (-2.159059518),
            (-7.059828867),
            5.924671028,
            (-1.916935691),
            1.996707344,
            (-3.877101873),
            3.947666061,
            11.38715899,
            (-8.343210833),
            1.194109867,
            (-1.244316975),
            3.73895491,
            (-4.406522465),
            (-20.66884863),
            3.020952989,
            0.2189908481,
            (-0.09942543549),
            (-0.927225562),
            0.1555224669,
            0.6994137909,
            (-0.08111721003),
            (-0.7565493881),
            0.4686588792,
            4.266058082,
            (-0.3717470262),
            (-3.920787807),
            0.0229856987,
            0.7039506341,
            (-0.5498352719),
            (-6.675140817),
            0.8279283559,
            (-2.234773608),
            (-1.622656137),
            5.187666221,
            6.802472048,
            39.13543412,
            2.784722096,
            6.979576616,
            25.7171676,
            4.495005873,
            8.068408272,
            93.47887103,
            4.158030104,
            9.313492566,
            57.18240483,
        ];
        atail3 = [
            (-19091.95061),
            (-3011.613928),
            20582.16203,
            4242.91843,
            (-2377.091102),
            (-1504.820043),
            19884.0465,
            2725.150544,
            (-21389.04845),
            (-3990.475093),
            2401.610097,
            1548.171792,
            (-946.5493963),
            490.1528941,
            986.9156625,
            (-489.326593),
            (-67.99278499),
            8.71117571,
            (-45.1573426),
            (-10.761065),
            210.7927312,
            11.41764141,
            (-178.0262808),
            0.7558830028,
            339.3806753,
            9.904695974,
            69.50583193,
            (-118.0271581),
            22.85935896,
            45.91014857,
            (-425.6607164),
            15.47250738,
            118.2988915,
            65.58594397,
            (-201.4478068),
            (-14.5706294),
            19.6987797,
            20.3009568,
            86.4540742,
            22.50403727,
            23.41617329,
            48.48140573,
            24.61031329,
            123.5395974,
            223.5367692,
            39.50824342,
            65.83385762,
            266.2948657,
        ];
        let unpack_1 = (9.0, 4.0, 10.0, 2.0, 10.0);
        rh = unpack_1.0;
        dr = unpack_1.1;
        g = unpack_1.2;
        d0 = unpack_1.3;
        deltady = unpack_1.4;
        dr2 = (dr * dr);
        c11 = ((1.0 + rh).powf(2.0) + dr2).sqrt();
        c12 = ((1.0 - rh).powf(2.0) + dr2).sqrt();
        c1 = (c11 - c12);
        spsc1 = (sps / c1);
        self.rps = ((0.5 * (c11 + c12)) * sps);
        r = (((x * x) + (y * y)) + (z * z)).sqrt();
        sq1 = ((r + rh).powf(2.0) + dr2).sqrt();
        sq2 = ((r - rh).powf(2.0) + dr2).sqrt();
        c = (sq1 - sq2);
        cs = (((r + rh) / sq1) - ((r - rh) / sq2));
        self.spss = ((spsc1 / r) * c);
        self.cpss = (1.0 - (self.spss).powf(2.0)).sqrt();
        self.dpsrr = (((sps / (r * r)) * ((cs * r) - c))
            / ((r * c1).powf(2.0) - (c * sps).powf(2.0)).sqrt());
        wfac = (y / ((y).powf(4.0) + 10000.0));
        w = (wfac * (y).powf(3.0));
        ws = ((40000.0 * y) * (wfac).powf(2.0));
        self.warp = ((g * sps) * w);
        self.xs = ((x * self.cpss) - (z * self.spss));
        self.zsww = ((z * self.cpss) + (x * self.spss));
        self.zs = (self.zsww + self.warp);
        self.dxsx = (self.cpss - ((x * self.zsww) * self.dpsrr));
        self.dxsy = (((-y) * self.zsww) * self.dpsrr);
        self.dxsz = ((-self.spss) - ((z * self.zsww) * self.dpsrr));
        self.dzsx = (self.spss + ((x * self.xs) * self.dpsrr));
        self.dzsy = (((self.xs * y) * self.dpsrr) + ((g * sps) * ws));
        self.dzsz = (self.cpss + ((self.xs * z) * self.dpsrr));
        self.d = (d0 + (deltady * (y / 20.0).powf(2.0)));
        dddy = ((deltady * y) * 0.005);
        self.dzetas = ((self.zs).powf(2.0) + (self.d).powf(2.0)).sqrt();
        self.ddzetadx = ((self.zs * self.dzsx) / self.dzetas);
        self.ddzetady = (((self.zs * self.dzsy) + (self.d * dddy)) / self.dzetas);
        self.ddzetadz = ((self.zs * self.dzsz) / self.dzetas);
        let unpack_2 = self.shlcar3x3(&arc, x, y, z, sps);
        wx = unpack_2.0;
        wy = unpack_2.1;
        wz = unpack_2.2;
        let unpack_3 = self.ringcurr96(x, y, z);
        hx = unpack_3.0;
        hy = unpack_3.1;
        hz = unpack_3.2;
        bxrc = (wx + hx);
        byrc = (wy + hy);
        bzrc = (wz + hz);
        let unpack_4 = self.shlcar3x3(&atail2, x, y, z, sps);
        wx = unpack_4.0;
        wy = unpack_4.1;
        wz = unpack_4.2;
        let unpack_5 = self.taildisk(x, y, z);
        hx = unpack_5.0;
        hy = unpack_5.1;
        hz = unpack_5.2;
        bxt2 = (wx + hx);
        byt2 = (wy + hy);
        bzt2 = (wz + hz);
        let unpack_6 = self.shlcar3x3(&atail3, x, y, z, sps);
        wx = unpack_6.0;
        wy = unpack_6.1;
        wz = unpack_6.2;
        let unpack_7 = self.tail87(x, z);
        hx = unpack_7.0;
        hz = unpack_7.1;
        bxt3 = (wx + hx);
        byt3 = wy;
        bzt3 = (wz + hz);
        return (bxrc, byrc, bzrc, bxt2, byt2, bzt2, bxt3, byt3, bzt3);
    }

    fn shlcar3x3(
        &mut self,
        mut a: &[f64],
        mut x: f64,
        mut y: f64,
        mut z: f64,
        mut sps: f64,
    ) -> (f64, f64, f64) {
        let mut cps: f64 = f64::NAN;
        let mut cypi: f64 = f64::NAN;
        let mut cyqi: f64 = f64::NAN;
        let mut czrk: f64 = f64::NAN;
        let mut czsk: f64 = f64::NAN;
        let mut dx: f64 = f64::NAN;
        let mut dy: f64 = f64::NAN;
        let mut dz: f64 = f64::NAN;
        let mut epr: f64 = f64::NAN;
        let mut eqs: f64 = f64::NAN;
        let mut hx: f64 = f64::NAN;
        let mut hy: f64 = f64::NAN;
        let mut hz: f64 = f64::NAN;
        let mut i: f64 = f64::NAN;
        let mut k: f64 = f64::NAN;
        let mut l: f64 = f64::NAN;
        let mut m: f64 = f64::NAN;
        let mut n: f64 = f64::NAN;
        let mut p: f64 = f64::NAN;
        let mut q: f64 = f64::NAN;
        let mut r: f64 = f64::NAN;
        let mut s: f64 = f64::NAN;
        let mut s3ps: f64 = f64::NAN;
        let mut sqpr: f64 = f64::NAN;
        let mut sqqs: f64 = f64::NAN;
        let mut sypi: f64 = f64::NAN;
        let mut syqi: f64 = f64::NAN;
        let mut szrk: f64 = f64::NAN;
        let mut szsk: f64 = f64::NAN;
        cps = (1.0 - (sps).powf(2.0)).sqrt();
        s3ps = ((4.0 * (cps).powf(2.0)) - 1.0);
        let unpack_1 = [0.0; 3];
        hx = unpack_1[0];
        hy = unpack_1[1];
        hz = unpack_1[2];
        l = 0.0;
        for m_index in 0..(2.0) as usize {
            m = m_index as f64;
            for i_index in 0..(3.0) as usize {
                i = i_index as f64;
                p = a[(36.0 + i) as usize];
                q = a[(42.0 + i) as usize];
                cypi = (y / p).cos();
                cyqi = (y / q).cos();
                sypi = (y / p).sin();
                syqi = (y / q).sin();
                for k_index in 0..(3.0) as usize {
                    k = k_index as f64;
                    r = a[(39.0 + k) as usize];
                    s = a[(45.0 + k) as usize];
                    szrk = (z / r).sin();
                    czsk = (z / s).cos();
                    czrk = (z / r).cos();
                    szsk = (z / s).sin();
                    sqpr = ((1.0 / (p).powf(2.0)) + (1.0 / (r).powf(2.0))).sqrt();
                    sqqs = ((1.0 / (q).powf(2.0)) + (1.0 / (s).powf(2.0))).sqrt();
                    epr = (x * sqpr).exp();
                    eqs = (x * sqqs).exp();
                    for n_index in 0..(2.0) as usize {
                        n = n_index as f64;
                        if (m == 0.0) {
                            if (n == 0.0) {
                                dx = ((((-sqpr) * epr) * cypi) * szrk);
                                dy = (((epr / p) * sypi) * szrk);
                                dz = ((((-epr) / r) * cypi) * czrk);
                                hx = (hx + (a[(l) as usize] * dx));
                                hy = (hy + (a[(l) as usize] * dy));
                                hz = (hz + (a[(l) as usize] * dz));
                            } else {
                                dx = (dx * cps);
                                dy = (dy * cps);
                                dz = (dz * cps);
                                hx = (hx + (a[(l) as usize] * dx));
                                hy = (hy + (a[(l) as usize] * dy));
                                hz = (hz + (a[(l) as usize] * dz));
                            }
                        } else {
                            if (n == 0.0) {
                                dx = (((((-sps) * sqqs) * eqs) * cyqi) * czsk);
                                dy = ((((sps * eqs) / q) * syqi) * czsk);
                                dz = ((((sps * eqs) / s) * cyqi) * szsk);
                                hx = (hx + (a[(l) as usize] * dx));
                                hy = (hy + (a[(l) as usize] * dy));
                                hz = (hz + (a[(l) as usize] * dz));
                            } else {
                                dx = (dx * s3ps);
                                dy = (dy * s3ps);
                                dz = (dz * s3ps);
                                hx = (hx + (a[(l) as usize] * dx));
                                hy = (hy + (a[(l) as usize] * dy));
                                hz = (hz + (a[(l) as usize] * dz));
                            }
                        }
                        l += 1.0;
                    }
                }
            }
        }
        return (hx, hy, hz);
    }

    fn ringcurr96(&mut self, mut x: f64, mut y: f64, mut z: f64) -> (f64, f64, f64) {
        let mut as0: f64 = f64::NAN;
        let mut beta: [f64; 2] = [f64::NAN; 2];
        let mut bi: f64 = f64::NAN;
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut d: f64 = f64::NAN;
        let mut d0: f64 = f64::NAN;
        let mut dasds1: f64 = f64::NAN;
        let mut dasds2: f64 = f64::NAN;
        let mut dasdx: f64 = f64::NAN;
        let mut dasdy: f64 = f64::NAN;
        let mut dasdz: f64 = f64::NAN;
        let mut dddx: f64 = f64::NAN;
        let mut ddzetadx: f64 = f64::NAN;
        let mut ddzetady: f64 = f64::NAN;
        let mut ddzetadz: f64 = f64::NAN;
        let mut deltadx: f64 = f64::NAN;
        let mut drhosdx: f64 = f64::NAN;
        let mut drhosdy: f64 = f64::NAN;
        let mut drhosdz: f64 = f64::NAN;
        let mut ds1ddz: f64 = f64::NAN;
        let mut ds1drhos: f64 = f64::NAN;
        let mut ds1dx: f64 = f64::NAN;
        let mut ds1dy: f64 = f64::NAN;
        let mut ds1dz: f64 = f64::NAN;
        let mut ds2ddz: f64 = f64::NAN;
        let mut ds2drhos: f64 = f64::NAN;
        let mut ds2dx: f64 = f64::NAN;
        let mut ds2dy: f64 = f64::NAN;
        let mut ds2dz: f64 = f64::NAN;
        let mut dzetas: f64 = f64::NAN;
        let mut dzsy: f64 = f64::NAN;
        let mut f: [f64; 2] = [f64::NAN; 2];
        let mut fac1: f64 = f64::NAN;
        let mut fac2: f64 = f64::NAN;
        let mut fdx: f64 = f64::NAN;
        let mut i: f64 = f64::NAN;
        let mut rhos: f64 = f64::NAN;
        let mut s1: f64 = f64::NAN;
        let mut s1ps2: f64 = f64::NAN;
        let mut s1ps2sq: f64 = f64::NAN;
        let mut s1ts2: f64 = f64::NAN;
        let mut s2: f64 = f64::NAN;
        let mut term1: f64 = f64::NAN;
        let mut xd: f64 = f64::NAN;
        let mut xldx: f64 = f64::NAN;
        let mut xxd: f64 = f64::NAN;
        let mut zs: f64 = f64::NAN;
        let unpack_1 = (2.0, 0.0, 0.0, 4.0);
        d0 = unpack_1.0;
        deltadx = unpack_1.1;
        xd = unpack_1.2;
        xldx = unpack_1.3;
        f = [569.895366, (-1603.386993)];
        beta = [2.722188, 3.766875];
        dzsy = ((self.xs * y) * self.dpsrr);
        xxd = (x - xd);
        fdx = (0.5 * (1.0 + (xxd / ((xxd).powf(2.0) + (xldx).powf(2.0)).sqrt())));
        dddx = (((deltadx * 0.5) * (xldx).powf(2.0))
            / (((xxd).powf(2.0) + (xldx).powf(2.0)).sqrt()).powf(3.0));
        d = (d0 + (deltadx * fdx));
        zs = self.zsww;
        dzetas = ((zs).powf(2.0) + (d).powf(2.0)).sqrt();
        rhos = ((self.xs).powf(2.0) + (y).powf(2.0)).sqrt();
        ddzetadx = (((zs * self.dzsx) + (d * dddx)) / dzetas);
        ddzetady = ((zs * dzsy) / dzetas);
        ddzetadz = ((zs * self.dzsz) / dzetas);
        if (rhos < 1e-05) {
            drhosdx = 0.0;
            drhosdy = {
                let v = y;
                if v > 0.0 {
                    1.0
                } else if v < 0.0 {
                    -1.0
                } else {
                    0.0
                }
            };
            drhosdz = 0.0;
        } else {
            drhosdx = ((self.xs * self.dxsx) / rhos);
            drhosdy = (((self.xs * self.dxsy) + y) / rhos);
            drhosdz = ((self.xs * self.dxsz) / rhos);
        }
        let unpack_2 = [0.0; 3];
        bx = unpack_2[0];
        by = unpack_2[1];
        bz = unpack_2[2];
        for i_index in 0..(2.0) as usize {
            i = i_index as f64;
            bi = beta[(i) as usize];
            s1 = ((dzetas + bi).powf(2.0) + (rhos + bi).powf(2.0)).sqrt();
            s2 = ((dzetas + bi).powf(2.0) + (rhos - bi).powf(2.0)).sqrt();
            ds1ddz = ((dzetas + bi) / s1);
            ds2ddz = ((dzetas + bi) / s2);
            ds1drhos = ((rhos + bi) / s1);
            ds2drhos = ((rhos - bi) / s2);
            ds1dx = ((ds1ddz * ddzetadx) + (ds1drhos * drhosdx));
            ds1dy = ((ds1ddz * ddzetady) + (ds1drhos * drhosdy));
            ds1dz = ((ds1ddz * ddzetadz) + (ds1drhos * drhosdz));
            ds2dx = ((ds2ddz * ddzetadx) + (ds2drhos * drhosdx));
            ds2dy = ((ds2ddz * ddzetady) + (ds2drhos * drhosdy));
            ds2dz = ((ds2ddz * ddzetadz) + (ds2drhos * drhosdz));
            s1ts2 = (s1 * s2);
            s1ps2 = (s1 + s2);
            s1ps2sq = (s1ps2).powf(2.0);
            fac1 = (s1ps2sq - (2.0 * bi).powf(2.0)).sqrt();
            as0 = (fac1 / (s1ts2 * s1ps2sq));
            term1 = (1.0 / ((s1ts2 * s1ps2) * fac1));
            fac2 = (as0 / s1ps2sq);
            dasds1 = (term1 - ((fac2 / s1) * ((s2 * s2) + (s1 * ((3.0 * s1) + (4.0 * s2))))));
            dasds2 = (term1 - ((fac2 / s2) * ((s1 * s1) + (s2 * ((3.0 * s2) + (4.0 * s1))))));
            dasdx = ((dasds1 * ds1dx) + (dasds2 * ds2dx));
            dasdy = ((dasds1 * ds1dy) + (dasds2 * ds2dy));
            dasdz = ((dasds1 * ds1dz) + (dasds2 * ds2dz));
            bx = (bx
                + (f[(i) as usize]
                    * (((((2.0 * as0) + (y * dasdy)) * self.spss) - (self.xs * dasdz))
                        + ((as0 * self.dpsrr) * (((y).powf(2.0) * self.cpss) + (z * zs))))));
            by = (by
                - ((f[(i) as usize] * y)
                    * ((((as0 * self.dpsrr) * self.xs) + (dasdz * self.cpss))
                        + (dasdx * self.spss))));
            bz = (bz
                + (f[(i) as usize]
                    * (((((2.0 * as0) + (y * dasdy)) * self.cpss) + (self.xs * dasdx))
                        - ((as0 * self.dpsrr) * ((x * zs) + ((y).powf(2.0) * self.spss))))));
        }
        return (bx, by, bz);
    }

    fn taildisk(&mut self, mut x: f64, mut y: f64, mut z: f64) -> (f64, f64, f64) {
        let mut as0: f64 = f64::NAN;
        let mut beta: [f64; 4] = [f64::NAN; 4];
        let mut bi: f64 = f64::NAN;
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut dasds1: f64 = f64::NAN;
        let mut dasds2: f64 = f64::NAN;
        let mut dasdx: f64 = f64::NAN;
        let mut dasdy: f64 = f64::NAN;
        let mut dasdz: f64 = f64::NAN;
        let mut drhosdx: f64 = f64::NAN;
        let mut drhosdy: f64 = f64::NAN;
        let mut drhosdz: f64 = f64::NAN;
        let mut ds1ddz: f64 = f64::NAN;
        let mut ds1drhos: f64 = f64::NAN;
        let mut ds1dx: f64 = f64::NAN;
        let mut ds1dy: f64 = f64::NAN;
        let mut ds1dz: f64 = f64::NAN;
        let mut ds2ddz: f64 = f64::NAN;
        let mut ds2drhos: f64 = f64::NAN;
        let mut ds2dx: f64 = f64::NAN;
        let mut ds2dy: f64 = f64::NAN;
        let mut ds2dz: f64 = f64::NAN;
        let mut f: [f64; 4] = [f64::NAN; 4];
        let mut fac1: f64 = f64::NAN;
        let mut fac2: f64 = f64::NAN;
        let mut i: f64 = f64::NAN;
        let mut rhos: f64 = f64::NAN;
        let mut s1: f64 = f64::NAN;
        let mut s1ps2: f64 = f64::NAN;
        let mut s1ps2sq: f64 = f64::NAN;
        let mut s1ts2: f64 = f64::NAN;
        let mut s2: f64 = f64::NAN;
        let mut term1: f64 = f64::NAN;
        let mut xshift: f64 = f64::NAN;
        xshift = 4.5;
        f = [(-745796.7338), 1176470.141, (-444610.529), (-57508.01028)];
        beta = [7.925, 8.085, 8.47125, 27.895];
        rhos = ((self.xs - xshift).powf(2.0) + (y).powf(2.0)).sqrt();
        if (rhos < 1e-05) {
            drhosdx = 0.0;
            drhosdy = {
                let v = y;
                if v > 0.0 {
                    1.0
                } else if v < 0.0 {
                    -1.0
                } else {
                    0.0
                }
            };
            drhosdz = 0.0;
        } else {
            drhosdx = (((self.xs - xshift) * self.dxsx) / rhos);
            drhosdy = ((((self.xs - xshift) * self.dxsy) + y) / rhos);
            drhosdz = (((self.xs - xshift) * self.dxsz) / rhos);
        }
        let unpack_1 = [0.0; 3];
        bx = unpack_1[0];
        by = unpack_1[1];
        bz = unpack_1[2];
        for i_index in 0..(4.0) as usize {
            i = i_index as f64;
            bi = beta[(i) as usize];
            s1 = ((self.dzetas + bi).powf(2.0) + (rhos + bi).powf(2.0)).sqrt();
            s2 = ((self.dzetas + bi).powf(2.0) + (rhos - bi).powf(2.0)).sqrt();
            ds1ddz = ((self.dzetas + bi) / s1);
            ds2ddz = ((self.dzetas + bi) / s2);
            ds1drhos = ((rhos + bi) / s1);
            ds2drhos = ((rhos - bi) / s2);
            ds1dx = ((ds1ddz * self.ddzetadx) + (ds1drhos * drhosdx));
            ds1dy = ((ds1ddz * self.ddzetady) + (ds1drhos * drhosdy));
            ds1dz = ((ds1ddz * self.ddzetadz) + (ds1drhos * drhosdz));
            ds2dx = ((ds2ddz * self.ddzetadx) + (ds2drhos * drhosdx));
            ds2dy = ((ds2ddz * self.ddzetady) + (ds2drhos * drhosdy));
            ds2dz = ((ds2ddz * self.ddzetadz) + (ds2drhos * drhosdz));
            s1ts2 = (s1 * s2);
            s1ps2 = (s1 + s2);
            s1ps2sq = (s1ps2).powf(2.0);
            fac1 = (s1ps2sq - (2.0 * bi).powf(2.0)).sqrt();
            as0 = (fac1 / (s1ts2 * s1ps2sq));
            term1 = (1.0 / ((s1ts2 * s1ps2) * fac1));
            fac2 = (as0 / s1ps2sq);
            dasds1 = (term1 - ((fac2 / s1) * ((s2 * s2) + (s1 * ((3.0 * s1) + (4.0 * s2))))));
            dasds2 = (term1 - ((fac2 / s2) * ((s1 * s1) + (s2 * ((3.0 * s2) + (4.0 * s1))))));
            dasdx = ((dasds1 * ds1dx) + (dasds2 * ds2dx));
            dasdy = ((dasds1 * ds1dy) + (dasds2 * ds2dy));
            dasdz = ((dasds1 * ds1dz) + (dasds2 * ds2dz));
            bx = (bx
                + (f[(i) as usize]
                    * (((((2.0 * as0) + (y * dasdy)) * self.spss)
                        - ((self.xs - xshift) * dasdz))
                        + ((as0 * self.dpsrr) * (((y).powf(2.0) * self.cpss) + (z * self.zsww))))));
            by = (by
                - ((f[(i) as usize] * y)
                    * ((((as0 * self.dpsrr) * self.xs) + (dasdz * self.cpss))
                        + (dasdx * self.spss))));
            bz = (bz
                + (f[(i) as usize]
                    * (((((2.0 * as0) + (y * dasdy)) * self.cpss)
                        + ((self.xs - xshift) * dasdx))
                        - ((as0 * self.dpsrr) * ((x * self.zsww) + ((y).powf(2.0) * self.spss))))));
        }
        return (bx, by, bz);
    }

    fn tail87(&mut self, mut x: f64, mut z: f64) -> (f64, f64) {
        let mut adln: f64 = f64::NAN;
        let mut aln: f64 = f64::NAN;
        let mut b: f64 = f64::NAN;
        let mut b0: f64 = f64::NAN;
        let mut b1: f64 = f64::NAN;
        let mut b2: f64 = f64::NAN;
        let mut b20: f64 = f64::NAN;
        let mut b2m: f64 = f64::NAN;
        let mut b2p: f64 = f64::NAN;
        let mut bm: f64 = f64::NAN;
        let mut bp: f64 = f64::NAN;
        let mut bx: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut d2: f64 = f64::NAN;
        let mut dd: f64 = f64::NAN;
        let mut f: f64 = f64::NAN;
        let mut fm: f64 = f64::NAN;
        let mut fp: f64 = f64::NAN;
        let mut g1: f64 = f64::NAN;
        let mut g1m: f64 = f64::NAN;
        let mut g1p: f64 = f64::NAN;
        let mut g2: f64 = f64::NAN;
        let mut g2m: f64 = f64::NAN;
        let mut g2p: f64 = f64::NAN;
        let mut hpi: f64 = f64::NAN;
        let mut rt: f64 = f64::NAN;
        let mut s0: f64 = f64::NAN;
        let mut s0m: f64 = f64::NAN;
        let mut s0p: f64 = f64::NAN;
        let mut s1: f64 = f64::NAN;
        let mut s1m: f64 = f64::NAN;
        let mut s1p: f64 = f64::NAN;
        let mut s2: f64 = f64::NAN;
        let mut s2m: f64 = f64::NAN;
        let mut s2p: f64 = f64::NAN;
        let mut tscale: f64 = f64::NAN;
        let mut x1: f64 = f64::NAN;
        let mut x2: f64 = f64::NAN;
        let mut xa1: f64 = f64::NAN;
        let mut xa2: f64 = f64::NAN;
        let mut xam1: f64 = f64::NAN;
        let mut xam2: f64 = f64::NAN;
        let mut xap1: f64 = f64::NAN;
        let mut xap2: f64 = f64::NAN;
        let mut xc1: f64 = f64::NAN;
        let mut xc12: f64 = f64::NAN;
        let mut xc2: f64 = f64::NAN;
        let mut xc22: f64 = f64::NAN;
        let mut xln1: f64 = f64::NAN;
        let mut xln2: f64 = f64::NAN;
        let mut xlnm1: f64 = f64::NAN;
        let mut xlnm2: f64 = f64::NAN;
        let mut xlnp1: f64 = f64::NAN;
        let mut xlnp2: f64 = f64::NAN;
        let mut xn: f64 = f64::NAN;
        let mut xn21: f64 = f64::NAN;
        let mut xna: f64 = f64::NAN;
        let mut xnam: f64 = f64::NAN;
        let mut xnap: f64 = f64::NAN;
        let mut xnr: f64 = f64::NAN;
        let mut xnx: f64 = f64::NAN;
        let mut xnx2: f64 = f64::NAN;
        let mut xr2: f64 = f64::NAN;
        let mut zm: f64 = f64::NAN;
        let mut zp: f64 = f64::NAN;
        let mut zs: f64 = f64::NAN;
        dd = 3.0;
        let unpack_1 = (
            1.5707963,
            40.0,
            (-10.0),
            (-1.261),
            (-0.663),
            0.391734,
            5.89715,
            24.6833,
            76.37,
            (-0.1071),
            0.13238005,
        );
        hpi = unpack_1.0;
        rt = unpack_1.1;
        xn = unpack_1.2;
        x1 = unpack_1.3;
        x2 = unpack_1.4;
        b0 = unpack_1.5;
        b1 = unpack_1.6;
        b2 = unpack_1.7;
        xn21 = unpack_1.8;
        xnr = unpack_1.9;
        adln = unpack_1.10;
        tscale = 1.0;
        b0 = 0.391734;
        b1 = (5.89715 * tscale);
        b2 = (24.6833 * (tscale).powf(2.0));
        xn21 = (xn - x1).powf(2.0);
        xnr = (1.0 / (xn - x2));
        adln = (-((xnr).powf(2.0) * xn21).ln());
        zs = ((z - self.rps) + self.warp);
        zp = (z - rt);
        zm = (z + rt);
        xnx = (xn - x);
        xnx2 = (xnx).powf(2.0);
        xc1 = (x - x1);
        xc2 = (x - x2);
        xc22 = (xc2).powf(2.0);
        xr2 = (xc2 * xnr);
        xc12 = (xc1).powf(2.0);
        d2 = (dd).powf(2.0);
        b20 = ((zs).powf(2.0) + d2);
        b2p = ((zp).powf(2.0) + d2);
        b2m = ((zm).powf(2.0) + d2);
        b = (b20).sqrt();
        bp = (b2p).sqrt();
        bm = (b2m).sqrt();
        xa1 = (xc12 + b20);
        xap1 = (xc12 + b2p);
        xam1 = (xc12 + b2m);
        xa2 = (1.0 / (xc22 + b20));
        xap2 = (1.0 / (xc22 + b2p));
        xam2 = (1.0 / (xc22 + b2m));
        xna = (xnx2 + b20);
        xnap = (xnx2 + b2p);
        xnam = (xnx2 + b2m);
        f = (b20 - xc22);
        fp = (b2p - xc22);
        fm = (b2m - xc22);
        xln1 = (xn21 / xna).ln();
        xlnp1 = (xn21 / xnap).ln();
        xlnm1 = (xn21 / xnam).ln();
        xln2 = (xln1 + adln);
        xlnp2 = (xlnp1 + adln);
        xlnm2 = (xlnm1 + adln);
        aln = (0.25 * ((xlnp1 + xlnm1) - (2.0 * xln1)));
        s0 = (((xnx / b).atan() + hpi) / b);
        s0p = (((xnx / bp).atan() + hpi) / bp);
        s0m = (((xnx / bm).atan() + hpi) / bm);
        s1 = (((xln1 * 0.5) + (xc1 * s0)) / xa1);
        s1p = (((xlnp1 * 0.5) + (xc1 * s0p)) / xap1);
        s1m = (((xlnm1 * 0.5) + (xc1 * s0m)) / xam1);
        s2 = (((((xc2 * xa2) * xln2) - xnr) - ((f * xa2) * s0)) * xa2);
        s2p = (((((xc2 * xap2) * xlnp2) - xnr) - ((fp * xap2) * s0p)) * xap2);
        s2m = (((((xc2 * xam2) * xlnm2) - xnr) - ((fm * xam2) * s0m)) * xam2);
        g1 = (((b20 * s0) - ((0.5 * xc1) * xln1)) / xa1);
        g1p = (((b2p * s0p) - ((0.5 * xc1) * xlnp1)) / xap1);
        g1m = (((b2m * s0m) - ((0.5 * xc1) * xlnm1)) / xam1);
        g2 = ((((((0.5 * f) * xln2) + (((2.0 * s0) * b20) * xc2)) * xa2) + xr2) * xa2);
        g2p = ((((((0.5 * fp) * xlnp2) + (((2.0 * s0p) * b2p) * xc2)) * xap2) + xr2) * xap2);
        g2m = ((((((0.5 * fm) * xlnm2) + (((2.0 * s0m) * b2m) * xc2)) * xam2) + xr2) * xam2);
        bx = (((b0 * ((zs * s0) - (0.5 * ((zp * s0p) + (zm * s0m)))))
            + (b1 * ((zs * s1) - (0.5 * ((zp * s1p) + (zm * s1m))))))
            + (b2 * ((zs * s2) - (0.5 * ((zp * s2p) + (zm * s2m))))));
        bz = (((b0 * aln) + (b1 * (g1 - (0.5 * (g1p + g1m))))) + (b2 * (g2 - (0.5 * (g2p + g2m)))));
        return (bx, bz);
    }

    fn birk1tot_02(&mut self, mut ps: f64, mut x: f64, mut y: f64, mut z: f64) -> (f64, f64, f64) {
        let mut bsx: f64 = f64::NAN;
        let mut bsy: f64 = f64::NAN;
        let mut bsz: f64 = f64::NAN;
        let mut bx: f64 = f64::NAN;
        let mut bx1: f64 = f64::NAN;
        let mut bx2: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut by1: f64 = f64::NAN;
        let mut by2: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut bz1: f64 = f64::NAN;
        let mut bz2: f64 = f64::NAN;
        let mut c: f64 = f64::NAN;
        let mut c1: [f64; 26] = [f64::NAN; 26];
        let mut c2: [f64; 79] = [f64::NAN; 79];
        let mut cpsas: f64 = f64::NAN;
        let mut ct01as: f64 = f64::NAN;
        let mut ct02as: f64 = f64::NAN;
        let mut d1: [[f64; 26]; 3] = [[f64::NAN; 26]; 3];
        let mut d2: [[f64; 79]; 3] = [[f64::NAN; 79]; 3];
        let mut dr2: f64 = f64::NAN;
        let mut ds: f64 = f64::NAN;
        let mut dtet: f64 = f64::NAN;
        let mut dtet0: f64 = f64::NAN;
        let mut dtetdn: f64 = f64::NAN;
        let mut f: f64 = f64::NAN;
        let mut frac: f64 = f64::NAN;
        let mut i: f64 = f64::NAN;
        let mut loc: f64 = f64::NAN;
        let mut pas: f64 = f64::NAN;
        let mut q: f64 = f64::NAN;
        let mut r: f64 = f64::NAN;
        let mut r2: f64 = f64::NAN;
        let mut r3: f64 = f64::NAN;
        let mut rmrh: f64 = f64::NAN;
        let mut rprh: f64 = f64::NAN;
        let mut sps: f64 = f64::NAN;
        let mut spsas: f64 = f64::NAN;
        let mut sqm: f64 = f64::NAN;
        let mut sqp: f64 = f64::NAN;
        let mut sqr: f64 = f64::NAN;
        let mut ss: f64 = f64::NAN;
        let mut st01as: f64 = f64::NAN;
        let mut st02as: f64 = f64::NAN;
        let mut stas: f64 = f64::NAN;
        let mut t01: f64 = f64::NAN;
        let mut t02: f64 = f64::NAN;
        let mut tas: f64 = f64::NAN;
        let mut tet0: f64 = f64::NAN;
        let mut tetr1n: f64 = f64::NAN;
        let mut tetr1s: f64 = f64::NAN;
        let mut tnoonn: f64 = f64::NAN;
        let mut tnoons: f64 = f64::NAN;
        let mut x1: f64 = f64::NAN;
        let mut x2: f64 = f64::NAN;
        let mut xas: f64 = f64::NAN;
        let mut xas1: f64 = f64::NAN;
        let mut xas2: f64 = f64::NAN;
        let mut xi: [f64; 4] = [f64::NAN; 4];
        let mut xltday: f64 = f64::NAN;
        let mut xltnght: f64 = f64::NAN;
        let mut y1: f64 = f64::NAN;
        let mut y2: f64 = f64::NAN;
        let mut z1: f64 = f64::NAN;
        let mut z2: f64 = f64::NAN;
        let mut zas: f64 = f64::NAN;
        let mut zas1: f64 = f64::NAN;
        let mut zas2: f64 = f64::NAN;
        c1 = [
            (-0.000911582),
            (-0.00376654),
            (-0.00727423),
            (-0.00270084),
            (-0.00123899),
            (-0.00154387),
            (-0.0034004),
            (-0.0191858),
            (-0.0518979),
            0.0635061,
            0.44068,
            (-0.39657),
            0.00561238,
            0.00160938,
            (-0.00451229),
            (-0.0025181),
            (-0.00151599),
            (-0.00133665),
            (-0.000962089),
            (-0.0272085),
            (-0.0524319),
            0.0717024,
            0.523439,
            (-0.405015),
            (-89.5587),
            23.2806,
        ];
        c2 = [
            6.04133,
            0.305415,
            0.00606066,
            0.000128379,
            (-1.79406e-05),
            1.41714,
            (-27.2586),
            (-4.28833),
            (-1.30675),
            35.5607,
            8.95792,
            0.000961617,
            (-0.000801477),
            (-0.000782795),
            (-1.65242),
            (-16.5242),
            (-5.33798),
            0.000424878,
            0.000331787,
            (-0.000704305),
            0.000844342,
            9.53682e-05,
            0.000886271,
            25.112,
            20.9299,
            5.14569,
            (-44.167),
            (-51.0672),
            (-1.87725),
            20.2998,
            48.7505,
            (-2.97415),
            3.35184,
            (-54.2921),
            (-0.838712),
            (-10.5123),
            70.7594,
            (-4.94104),
            0.000106166,
            0.000465791,
            (-0.000193719),
            10.8439,
            (-29.7968),
            8.08068,
            0.000463507,
            (-2.24475e-05),
            0.000177035,
            (-0.000317581),
            (-0.000264487),
            0.000102075,
            7.7139,
            10.1915,
            (-4.99797),
            (-23.1114),
            (-29.2043),
            12.2928,
            10.9542,
            33.6671,
            (-9.3851),
            0.000174615,
            (-7.89777e-07),
            0.000686047,
            4.60104e-05,
            (-0.00345216),
            0.00221871,
            0.0110078,
            (-0.00661373),
            0.00249201,
            0.0343978,
            (-1.93145e-06),
            4.93963e-06,
            (-5.35748e-05),
            1.91833e-05,
            (-0.000100496),
            (-0.000210103),
            (-0.00232195),
            0.00315335,
            (-0.013432),
            (-0.0263222),
        ];
        let unpack_1 = (
            1.00891,
            [2.28397, (-5.60831)],
            [1.86106, 7.83281],
            1.12541,
            0.945719,
        );
        self.tilt = unpack_1.0;
        self.xcentre = unpack_1.1;
        self.radius = unpack_1.2;
        self.dipx = unpack_1.3;
        self.dipy = unpack_1.4;
        let unpack_2 = ((-0.16), 0.08, 0.4);
        self.dx = unpack_2.0;
        self.scalein = unpack_2.1;
        self.scaleout = unpack_2.2;
        self.xx1 = [
            (-11.0),
            (-7.0),
            (-7.0),
            (-3.0),
            (-3.0),
            1.0,
            1.0,
            1.0,
            5.0,
            5.0,
            9.0,
            9.0,
        ];
        self.yy1 = [2.0, 0.0, 4.0, 2.0, 6.0, 0.0, 4.0, 8.0, 2.0, 6.0, 0.0, 4.0];
        self.xx2 = [
            (-10.0),
            (-7.0),
            (-4.0),
            (-4.0),
            0.0,
            4.0,
            4.0,
            7.0,
            10.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
        ];
        self.yy2 = [
            3.0, 6.0, 3.0, 9.0, 6.0, 3.0, 9.0, 6.0, 3.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        ];
        self.zz2 = [
            20.0, 20.0, 4.0, 20.0, 4.0, 4.0, 20.0, 20.0, 20.0, 2.0, 3.0, 4.5, 7.0, 10.0,
        ];
        let unpack_3 = (9.0, 4.0);
        self.rh = unpack_3.0;
        self.dr = unpack_3.1;
        let unpack_4 = (78.0, 70.0);
        xltday = unpack_4.0;
        xltnght = unpack_4.1;
        dtet0 = 0.034906;
        tnoonn = ((90.0 - xltday) * 0.01745329);
        tnoons = (std::f64::consts::PI - tnoonn);
        dtetdn = ((xltday - xltnght) * 0.01745329);
        dr2 = (self.dr).powf(2.0);
        sps = (ps).sin();
        r2 = (((x).powf(2.0) + (y).powf(2.0)) + (z).powf(2.0));
        r = (r2).sqrt();
        r3 = (r * r2);
        rmrh = (r - self.rh);
        rprh = (r + self.rh);
        sqm = ((rmrh).powf(2.0) + dr2).sqrt();
        sqp = ((rprh).powf(2.0) + dr2).sqrt();
        c = (sqp - sqm);
        q = (((self.rh + 1.0).powf(2.0) + dr2).sqrt() - ((self.rh - 1.0).powf(2.0) + dr2).sqrt());
        spsas = (((sps / r) * c) / q);
        cpsas = (1.0 - (spsas).powf(2.0)).sqrt();
        xas = ((x * cpsas) - (z * spsas));
        zas = ((x * spsas) + (z * cpsas));
        pas = 0.0;
        if ((xas != 0.0) || (y != 0.0)) {
            pas = (y).atan2(xas);
        }
        tas = (((xas).powf(2.0) + (y).powf(2.0)).sqrt()).atan2(zas);
        stas = (tas).sin();
        f = (stas / (((stas).powf(6.0) * (1.0 - r3)) + r3).powf(0.1666666667));
        tet0 = (f).asin();
        if (tas > 1.5707963) {
            tet0 = (std::f64::consts::PI - tet0);
        }
        dtet = (dtetdn * ((pas * 0.5).sin()).powf(2.0));
        tetr1n = (tnoonn + dtet);
        tetr1s = (tnoons - dtet);
        loc = 0.0;
        if ((tet0 < (tetr1n - dtet0)) || (tet0 > (tetr1s + dtet0))) {
            loc = 1.0;
        }
        if ((tet0 > (tetr1n + dtet0)) && (tet0 < (tetr1s - dtet0))) {
            loc = 2.0;
        }
        if ((tet0 >= (tetr1n - dtet0)) && (tet0 <= (tetr1n + dtet0))) {
            loc = 3.0;
        }
        if ((tet0 >= (tetr1s - dtet0)) && (tet0 <= (tetr1s + dtet0))) {
            loc = 4.0;
        }
        let unpack_5 = [0.0; 3];
        bx = unpack_5[0];
        by = unpack_5[1];
        bz = unpack_5[2];
        if (loc == 1.0) {
            xi = [x, y, z, ps];
            d1 = self.diploop1(&xi);
            for i_index in 0..(26.0) as usize {
                i = i_index as f64;
                bx = (bx + (c1[(i) as usize] * d1[(0.0) as usize][(i) as usize]));
                by = (by + (c1[(i) as usize] * d1[(1.0) as usize][(i) as usize]));
                bz = (bz + (c1[(i) as usize] * d1[(2.0) as usize][(i) as usize]));
            }
        } else {
            if (loc == 2.0) {
                xi = [x, y, z, ps];
                d2 = self.condip1(&xi);
                for i_index in 0..(79.0) as usize {
                    i = i_index as f64;
                    bx = (bx + (c2[(i) as usize] * d2[(0.0) as usize][(i) as usize]));
                    by = (by + (c2[(i) as usize] * d2[(1.0) as usize][(i) as usize]));
                    bz = (bz + (c2[(i) as usize] * d2[(2.0) as usize][(i) as usize]));
                }
            } else {
                if (loc == 3.0) {
                    t01 = (tetr1n - dtet0);
                    t02 = (tetr1n + dtet0);
                    sqr = (r).sqrt();
                    st01as =
                        (sqr / ((r3 + (1.0 / ((t01).sin()).powf(6.0))) - 1.0).powf(0.1666666667));
                    st02as =
                        (sqr / ((r3 + (1.0 / ((t02).sin()).powf(6.0))) - 1.0).powf(0.1666666667));
                    ct01as = (1.0 - (st01as).powf(2.0)).sqrt();
                    ct02as = (1.0 - (st02as).powf(2.0)).sqrt();
                    xas1 = ((r * st01as) * (pas).cos());
                    y1 = ((r * st01as) * (pas).sin());
                    zas1 = (r * ct01as);
                    x1 = ((xas1 * cpsas) + (zas1 * spsas));
                    z1 = (((-xas1) * spsas) + (zas1 * cpsas));
                    xi = [x1, y1, z1, ps];
                    d1 = self.diploop1(&xi);
                    let unpack_6 = [0.0; 3];
                    bx1 = unpack_6[0];
                    by1 = unpack_6[1];
                    bz1 = unpack_6[2];
                    for i_index in 0..(26.0) as usize {
                        i = i_index as f64;
                        bx1 = (bx1 + (c1[(i) as usize] * d1[(0.0) as usize][(i) as usize]));
                        by1 = (by1 + (c1[(i) as usize] * d1[(1.0) as usize][(i) as usize]));
                        bz1 = (bz1 + (c1[(i) as usize] * d1[(2.0) as usize][(i) as usize]));
                    }
                    xas2 = ((r * st02as) * (pas).cos());
                    y2 = ((r * st02as) * (pas).sin());
                    zas2 = (r * ct02as);
                    x2 = ((xas2 * cpsas) + (zas2 * spsas));
                    z2 = (((-xas2) * spsas) + (zas2 * cpsas));
                    xi = [x2, y2, z2, ps];
                    d2 = self.condip1(&xi);
                    let unpack_7 = [0.0; 3];
                    bx2 = unpack_7[0];
                    by2 = unpack_7[1];
                    bz2 = unpack_7[2];
                    for i_index in 0..(79.0) as usize {
                        i = i_index as f64;
                        bx2 = (bx2 + (c2[(i) as usize] * d2[(0.0) as usize][(i) as usize]));
                        by2 = (by2 + (c2[(i) as usize] * d2[(1.0) as usize][(i) as usize]));
                        bz2 = (bz2 + (c2[(i) as usize] * d2[(2.0) as usize][(i) as usize]));
                    }
                    ss = (((x2 - x1).powf(2.0) + (y2 - y1).powf(2.0)) + (z2 - z1).powf(2.0)).sqrt();
                    ds = (((x - x1).powf(2.0) + (y - y1).powf(2.0)) + (z - z1).powf(2.0)).sqrt();
                    frac = (ds / ss);
                    bx = ((bx1 * (1.0 - frac)) + (bx2 * frac));
                    by = ((by1 * (1.0 - frac)) + (by2 * frac));
                    bz = ((bz1 * (1.0 - frac)) + (bz2 * frac));
                } else {
                    if (loc == 4.0) {
                        t01 = (tetr1s - dtet0);
                        t02 = (tetr1s + dtet0);
                        sqr = (r).sqrt();
                        st01as = (sqr
                            / ((r3 + (1.0 / ((t01).sin()).powf(6.0))) - 1.0).powf(0.1666666667));
                        st02as = (sqr
                            / ((r3 + (1.0 / ((t02).sin()).powf(6.0))) - 1.0).powf(0.1666666667));
                        ct01as = (-(1.0 - (st01as).powf(2.0)).sqrt());
                        ct02as = (-(1.0 - (st02as).powf(2.0)).sqrt());
                        xas1 = ((r * st01as) * (pas).cos());
                        y1 = ((r * st01as) * (pas).sin());
                        zas1 = (r * ct01as);
                        x1 = ((xas1 * cpsas) + (zas1 * spsas));
                        z1 = (((-xas1) * spsas) + (zas1 * cpsas));
                        xi = [x1, y1, z1, ps];
                        d2 = self.condip1(&xi);
                        let unpack_8 = [0.0; 3];
                        bx1 = unpack_8[0];
                        by1 = unpack_8[1];
                        bz1 = unpack_8[2];
                        for i_index in 0..(79.0) as usize {
                            i = i_index as f64;
                            bx1 = (bx1 + (c2[(i) as usize] * d2[(0.0) as usize][(i) as usize]));
                            by1 = (by1 + (c2[(i) as usize] * d2[(1.0) as usize][(i) as usize]));
                            bz1 = (bz1 + (c2[(i) as usize] * d2[(2.0) as usize][(i) as usize]));
                        }
                        xas2 = ((r * st02as) * (pas).cos());
                        y2 = ((r * st02as) * (pas).sin());
                        zas2 = (r * ct02as);
                        x2 = ((xas2 * cpsas) + (zas2 * spsas));
                        z2 = (((-xas2) * spsas) + (zas2 * cpsas));
                        xi = [x2, y2, z2, ps];
                        d1 = self.diploop1(&xi);
                        let unpack_9 = [0.0; 3];
                        bx2 = unpack_9[0];
                        by2 = unpack_9[1];
                        bz2 = unpack_9[2];
                        for i_index in 0..(26.0) as usize {
                            i = i_index as f64;
                            bx2 = (bx2 + (c1[(i) as usize] * d1[(0.0) as usize][(i) as usize]));
                            by2 = (by2 + (c1[(i) as usize] * d1[(1.0) as usize][(i) as usize]));
                            bz2 = (bz2 + (c1[(i) as usize] * d1[(2.0) as usize][(i) as usize]));
                        }
                        ss = (((x2 - x1).powf(2.0) + (y2 - y1).powf(2.0)) + (z2 - z1).powf(2.0))
                            .sqrt();
                        ds =
                            (((x - x1).powf(2.0) + (y - y1).powf(2.0)) + (z - z1).powf(2.0)).sqrt();
                        frac = (ds / ss);
                        bx = ((bx1 * (1.0 - frac)) + (bx2 * frac));
                        by = ((by1 * (1.0 - frac)) + (by2 * frac));
                        bz = ((bz1 * (1.0 - frac)) + (bz2 * frac));
                    } else {
                        return (f64::NAN, f64::NAN, f64::NAN);
                    }
                }
            }
        }
        let unpack_10 = self.birk1shld(ps, x, y, z);
        bsx = unpack_10.0;
        bsy = unpack_10.1;
        bsz = unpack_10.2;
        bx = (bx + bsx);
        by = (by + bsy);
        bz = (bz + bsz);
        return (bx, by, bz);
    }

    fn diploop1(&mut self, mut xi: &[f64]) -> [[f64; 26]; 3] {
        let mut bx: f64 = f64::NAN;
        let mut bx1x: f64 = f64::NAN;
        let mut bx1y: f64 = f64::NAN;
        let mut bx1z: f64 = f64::NAN;
        let mut bx2x: f64 = f64::NAN;
        let mut bx2y: f64 = f64::NAN;
        let mut bx2z: f64 = f64::NAN;
        let mut bxoct1: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut by1x: f64 = f64::NAN;
        let mut by1y: f64 = f64::NAN;
        let mut by1z: f64 = f64::NAN;
        let mut by2x: f64 = f64::NAN;
        let mut by2y: f64 = f64::NAN;
        let mut by2z: f64 = f64::NAN;
        let mut byoct1: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut bz1x: f64 = f64::NAN;
        let mut bz1y: f64 = f64::NAN;
        let mut bz1z: f64 = f64::NAN;
        let mut bz2x: f64 = f64::NAN;
        let mut bz2y: f64 = f64::NAN;
        let mut bz2z: f64 = f64::NAN;
        let mut bzoct1: f64 = f64::NAN;
        let mut c: f64 = f64::NAN;
        let mut cpsas: f64 = f64::NAN;
        let mut d: [[f64; 26]; 3] = [[f64::NAN; 26]; 3];
        let mut dr2: f64 = f64::NAN;
        let mut i: f64 = f64::NAN;
        let mut ps: f64 = f64::NAN;
        let mut q: f64 = f64::NAN;
        let mut r: f64 = f64::NAN;
        let mut r2: f64 = f64::NAN;
        let mut rmrh: f64 = f64::NAN;
        let mut rprh: f64 = f64::NAN;
        let mut sps: f64 = f64::NAN;
        let mut spsas: f64 = f64::NAN;
        let mut sqm: f64 = f64::NAN;
        let mut sqp: f64 = f64::NAN;
        let mut x: f64 = f64::NAN;
        let mut xd: f64 = f64::NAN;
        let mut xoct1: f64 = f64::NAN;
        let mut xoct2: f64 = f64::NAN;
        let mut y: f64 = f64::NAN;
        let mut yd: f64 = f64::NAN;
        let mut yoct1: f64 = f64::NAN;
        let mut yoct2: f64 = f64::NAN;
        let mut z: f64 = f64::NAN;
        let mut zd: f64 = f64::NAN;
        let mut zoct1: f64 = f64::NAN;
        let mut zoct2: f64 = f64::NAN;
        let unpack_1 = xi;
        x = unpack_1[0];
        y = unpack_1[1];
        z = unpack_1[2];
        ps = unpack_1[3];
        sps = (ps).sin();
        d = [[f64::NAN; 26]; 3];
        for i_index in 0..(12.0) as usize {
            i = i_index as f64;
            r2 = ((self.xx1[(i) as usize] * self.dipx).powf(2.0)
                + (self.yy1[(i) as usize] * self.dipy).powf(2.0));
            r = (r2).sqrt();
            rmrh = (r - self.rh);
            rprh = (r + self.rh);
            dr2 = (self.dr).powf(2.0);
            sqm = ((rmrh).powf(2.0) + dr2).sqrt();
            sqp = ((rprh).powf(2.0) + dr2).sqrt();
            c = (sqp - sqm);
            q = (((self.rh + 1.0).powf(2.0) + dr2).sqrt()
                - ((self.rh - 1.0).powf(2.0) + dr2).sqrt());
            spsas = (((sps / r) * c) / q);
            cpsas = (1.0 - (spsas).powf(2.0)).sqrt();
            xd = ((self.xx1[(i) as usize] * self.dipx) * cpsas);
            yd = (self.yy1[(i) as usize] * self.dipy);
            zd = ((-(self.xx1[(i) as usize] * self.dipx)) * spsas);
            let unpack_2 = self.dipxyz((x - xd), (y - yd), (z - zd));
            bx1x = unpack_2.0;
            by1x = unpack_2.1;
            bz1x = unpack_2.2;
            bx1y = unpack_2.3;
            by1y = unpack_2.4;
            bz1y = unpack_2.5;
            bx1z = unpack_2.6;
            by1z = unpack_2.7;
            bz1z = unpack_2.8;
            if ((yd).abs() > 1e-10) {
                let unpack_3 = self.dipxyz((x - xd), (y + yd), (z - zd));
                bx2x = unpack_3.0;
                by2x = unpack_3.1;
                bz2x = unpack_3.2;
                bx2y = unpack_3.3;
                by2y = unpack_3.4;
                bz2y = unpack_3.5;
                bx2z = unpack_3.6;
                by2z = unpack_3.7;
                bz2z = unpack_3.8;
            } else {
                let unpack_4 = [0.0; 3];
                bx2x = unpack_4[0];
                by2x = unpack_4[1];
                bz2x = unpack_4[2];
                let unpack_5 = [0.0; 3];
                bx2z = unpack_5[0];
                by2z = unpack_5[1];
                bz2z = unpack_5[2];
            }
            d[(0.0) as usize][(i) as usize] = (bx1z + bx2z);
            d[(1.0) as usize][(i) as usize] = (by1z + by2z);
            d[(2.0) as usize][(i) as usize] = (bz1z + bz2z);
            d[(0.0) as usize][(i + 12.0) as usize] = ((bx1x + bx2x) * sps);
            d[(1.0) as usize][(i + 12.0) as usize] = ((by1x + by2x) * sps);
            d[(2.0) as usize][(i + 12.0) as usize] = ((bz1x + bz2x) * sps);
        }
        r2 = (self.xcentre[(0.0) as usize] + self.radius[(0.0) as usize]).powf(2.0);
        r = (r2).sqrt();
        rmrh = (r - self.rh);
        rprh = (r + self.rh);
        dr2 = (self.dr).powf(2.0);
        sqm = ((rmrh).powf(2.0) + dr2).sqrt();
        sqp = ((rprh).powf(2.0) + dr2).sqrt();
        c = (sqp - sqm);
        q = (((self.rh + 1.0).powf(2.0) + dr2).sqrt() - ((self.rh - 1.0).powf(2.0) + dr2).sqrt());
        spsas = (((sps / r) * c) / q);
        cpsas = (1.0 - (spsas).powf(2.0)).sqrt();
        xoct1 = ((x * cpsas) - (z * spsas));
        yoct1 = y;
        zoct1 = ((x * spsas) + (z * cpsas));
        let unpack_6 = self.crosslp(
            xoct1,
            yoct1,
            zoct1,
            self.xcentre[(0.0) as usize],
            self.radius[(0.0) as usize],
            self.tilt,
        );
        bxoct1 = unpack_6.0;
        byoct1 = unpack_6.1;
        bzoct1 = unpack_6.2;
        d[(0.0) as usize][(24.0) as usize] = ((bxoct1 * cpsas) + (bzoct1 * spsas));
        d[(1.0) as usize][(24.0) as usize] = byoct1;
        d[(2.0) as usize][(24.0) as usize] = (((-bxoct1) * spsas) + (bzoct1 * cpsas));
        r2 = (self.radius[(1.0) as usize] - self.xcentre[(1.0) as usize]).powf(2.0);
        r = (r2).sqrt();
        rmrh = (r - self.rh);
        rprh = (r + self.rh);
        dr2 = (self.dr).powf(2.0);
        sqm = ((rmrh).powf(2.0) + dr2).sqrt();
        sqp = ((rprh).powf(2.0) + dr2).sqrt();
        c = (sqp - sqm);
        q = (((self.rh + 1.0).powf(2.0) + dr2).sqrt() - ((self.rh - 1.0).powf(2.0) + dr2).sqrt());
        spsas = (((sps / r) * c) / q);
        cpsas = (1.0 - (spsas).powf(2.0)).sqrt();
        xoct2 = (((x * cpsas) - (z * spsas)) - self.xcentre[(1.0) as usize]);
        yoct2 = y;
        zoct2 = ((x * spsas) + (z * cpsas));
        let unpack_7 = self.circle(xoct2, yoct2, zoct2, self.radius[(1.0) as usize]);
        bx = unpack_7.0;
        by = unpack_7.1;
        bz = unpack_7.2;
        d[(0.0) as usize][(25.0) as usize] = ((bx * cpsas) + (bz * spsas));
        d[(1.0) as usize][(25.0) as usize] = by;
        d[(2.0) as usize][(25.0) as usize] = (((-bx) * spsas) + (bz * cpsas));
        return d;
    }

    fn dipxyz(
        &mut self,
        mut x: f64,
        mut y: f64,
        mut z: f64,
    ) -> (f64, f64, f64, f64, f64, f64, f64, f64, f64) {
        let mut bxx: f64 = f64::NAN;
        let mut bxy: f64 = f64::NAN;
        let mut bxz: f64 = f64::NAN;
        let mut byx: f64 = f64::NAN;
        let mut byy: f64 = f64::NAN;
        let mut byz: f64 = f64::NAN;
        let mut bzx: f64 = f64::NAN;
        let mut bzy: f64 = f64::NAN;
        let mut bzz: f64 = f64::NAN;
        let mut r2: f64 = f64::NAN;
        let mut x2: f64 = f64::NAN;
        let mut xmr5: f64 = f64::NAN;
        let mut xmr53: f64 = f64::NAN;
        let mut y2: f64 = f64::NAN;
        let mut z2: f64 = f64::NAN;
        x2 = (x).powf(2.0);
        y2 = (y).powf(2.0);
        z2 = (z).powf(2.0);
        r2 = ((x2 + y2) + z2);
        xmr5 = (30574.0 / ((r2 * r2) * (r2).sqrt()));
        xmr53 = (3.0 * xmr5);
        bxx = (xmr5 * ((3.0 * x2) - r2));
        byx = ((xmr53 * x) * y);
        bzx = ((xmr53 * x) * z);
        bxy = byx;
        byy = (xmr5 * ((3.0 * y2) - r2));
        bzy = ((xmr53 * y) * z);
        bxz = bzx;
        byz = bzy;
        bzz = (xmr5 * ((3.0 * z2) - r2));
        return (bxx, byx, bzx, bxy, byy, bzy, bxz, byz, bzz);
    }

    fn crosslp(
        &mut self,
        mut x: f64,
        mut y: f64,
        mut z: f64,
        mut xc: f64,
        mut rl: f64,
        mut al: f64,
    ) -> (f64, f64, f64) {
        let mut bx: f64 = f64::NAN;
        let mut bx1: f64 = f64::NAN;
        let mut bx2: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut by1: f64 = f64::NAN;
        let mut by2: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut bz1: f64 = f64::NAN;
        let mut bz2: f64 = f64::NAN;
        let mut cal: f64 = f64::NAN;
        let mut sal: f64 = f64::NAN;
        let mut y1: f64 = f64::NAN;
        let mut y2: f64 = f64::NAN;
        let mut z1: f64 = f64::NAN;
        let mut z2: f64 = f64::NAN;
        cal = (al).cos();
        sal = (al).sin();
        y1 = ((y * cal) - (z * sal));
        z1 = ((y * sal) + (z * cal));
        y2 = ((y * cal) + (z * sal));
        z2 = (((-y) * sal) + (z * cal));
        let unpack_1 = self.circle((x - xc), y1, z1, rl);
        bx1 = unpack_1.0;
        by1 = unpack_1.1;
        bz1 = unpack_1.2;
        let unpack_2 = self.circle((x - xc), y2, z2, rl);
        bx2 = unpack_2.0;
        by2 = unpack_2.1;
        bz2 = unpack_2.2;
        bx = (bx1 + bx2);
        by = (((by1 + by2) * cal) + ((bz1 - bz2) * sal));
        bz = (((-(by1 - by2)) * sal) + ((bz1 + bz2) * cal));
        return (bx, by, bz);
    }

    fn circle(&mut self, mut x: f64, mut y: f64, mut z: f64, mut rl: f64) -> (f64, f64, f64) {
        let mut brho: f64 = f64::NAN;
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut dl: f64 = f64::NAN;
        let mut e: f64 = f64::NAN;
        let mut k: f64 = f64::NAN;
        let mut r12: f64 = f64::NAN;
        let mut r2: f64 = f64::NAN;
        let mut r22: f64 = f64::NAN;
        let mut r32: f64 = f64::NAN;
        let mut rho: f64 = f64::NAN;
        let mut rho2: f64 = f64::NAN;
        let mut xk2: f64 = f64::NAN;
        let mut xk2s: f64 = f64::NAN;
        rho2 = ((x * x) + (y * y));
        rho = (rho2).sqrt();
        r22 = ((z * z) + (rho + rl).powf(2.0));
        r2 = (r22).sqrt();
        r12 = (r22 - ((4.0 * rho) * rl));
        r32 = (0.5 * (r12 + r22));
        xk2 = (1.0 - (r12 / r22));
        xk2s = (1.0 - xk2);
        dl = (1.0 / xk2s).ln();
        k = ((1.38629436112
            + (xk2s
                * (0.09666344259
                    + (xk2s
                        * (0.03590092383 + (xk2s * (0.03742563713 + (xk2s * 0.01451196212))))))))
            + (dl
                * (0.5
                    + (xk2s
                        * (0.12498593597
                            + (xk2s
                                * (0.06880248576
                                    + (xk2s * (0.03328355346 + (xk2s * 0.00441787012))))))))));
        e = ((1.0
            + (xk2s
                * (0.44325141463
                    + (xk2s
                        * (0.0626060122 + (xk2s * (0.04757383546 + (xk2s * 0.01736506451))))))))
            + ((dl * xk2s)
                * (0.2499836831
                    + (xk2s
                        * (0.09200180037 + (xk2s * (0.04069697526 + (xk2s * 0.00526449639))))))));
        if (rho > 1e-06) {
            brho = ((z / (rho2 * r2)) * (((r32 / r12) * e) - k));
        } else {
            brho = ((((((std::f64::consts::PI * rl) / r2) * (rl - rho)) / r12) * z) / (r32 - rho2));
        }
        bx = (brho * x);
        by = (brho * y);
        bz = ((k - ((e * (r32 - ((2.0 * rl) * rl))) / r12)) / r2);
        return (bx, by, bz);
    }

    fn condip1(&mut self, mut xi: &[f64]) -> [[f64; 79]; 3] {
        let mut bf: f64 = f64::NAN;
        let mut bt: f64 = f64::NAN;
        let mut bx1x: f64 = f64::NAN;
        let mut bx1y: f64 = f64::NAN;
        let mut bx1z: f64 = f64::NAN;
        let mut bx2x: f64 = f64::NAN;
        let mut bx2y: f64 = f64::NAN;
        let mut bx2z: f64 = f64::NAN;
        let mut bx3x: f64 = f64::NAN;
        let mut bx3y: f64 = f64::NAN;
        let mut bx3z: f64 = f64::NAN;
        let mut bx4x: f64 = f64::NAN;
        let mut bx4y: f64 = f64::NAN;
        let mut bx4z: f64 = f64::NAN;
        let mut bxsm: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut by1x: f64 = f64::NAN;
        let mut by1y: f64 = f64::NAN;
        let mut by1z: f64 = f64::NAN;
        let mut by2x: f64 = f64::NAN;
        let mut by2y: f64 = f64::NAN;
        let mut by2z: f64 = f64::NAN;
        let mut by3x: f64 = f64::NAN;
        let mut by3y: f64 = f64::NAN;
        let mut by3z: f64 = f64::NAN;
        let mut by4x: f64 = f64::NAN;
        let mut by4y: f64 = f64::NAN;
        let mut by4z: f64 = f64::NAN;
        let mut bz1x: f64 = f64::NAN;
        let mut bz1y: f64 = f64::NAN;
        let mut bz1z: f64 = f64::NAN;
        let mut bz2x: f64 = f64::NAN;
        let mut bz2y: f64 = f64::NAN;
        let mut bz2z: f64 = f64::NAN;
        let mut bz3x: f64 = f64::NAN;
        let mut bz3y: f64 = f64::NAN;
        let mut bz3z: f64 = f64::NAN;
        let mut bz4x: f64 = f64::NAN;
        let mut bz4y: f64 = f64::NAN;
        let mut bz4z: f64 = f64::NAN;
        let mut bzsm: f64 = f64::NAN;
        let mut c: f64 = f64::NAN;
        let mut cf: [f64; 5] = [f64::NAN; 5];
        let mut ch: f64 = f64::NAN;
        let mut cnh: f64 = f64::NAN;
        let mut cps: f64 = f64::NAN;
        let mut d: [[f64; 79]; 3] = [[f64::NAN; 79]; 3];
        let mut i: f64 = f64::NAN;
        let mut ix: f64 = f64::NAN;
        let mut iy: f64 = f64::NAN;
        let mut iz: f64 = f64::NAN;
        let mut m: f64 = f64::NAN;
        let mut m1: f64 = f64::NAN;
        let mut ps: f64 = f64::NAN;
        let mut r: f64 = f64::NAN;
        let mut r2: f64 = f64::NAN;
        let mut ro: f64 = f64::NAN;
        let mut ro2: f64 = f64::NAN;
        let mut s: f64 = f64::NAN;
        let mut sf: [f64; 5] = [f64::NAN; 5];
        let mut sh: f64 = f64::NAN;
        let mut sps: f64 = f64::NAN;
        let mut tnh: f64 = f64::NAN;
        let mut x: f64 = f64::NAN;
        let mut xd: f64 = f64::NAN;
        let mut xsm: f64 = f64::NAN;
        let mut y: f64 = f64::NAN;
        let mut yd: f64 = f64::NAN;
        let mut z: f64 = f64::NAN;
        let mut zd: f64 = f64::NAN;
        let mut zsm: f64 = f64::NAN;
        let unpack_1 = xi;
        x = unpack_1[0];
        y = unpack_1[1];
        z = unpack_1[2];
        ps = unpack_1[3];
        sps = (ps).sin();
        cps = (ps).cos();
        d = [[f64::NAN; 79]; 3];
        cf = [f64::NAN; 5];
        sf = [f64::NAN; 5];
        xsm = (((x * cps) - (z * sps)) - self.dx);
        zsm = ((z * cps) + (x * sps));
        ro2 = ((xsm).powf(2.0) + (y).powf(2.0));
        ro = (ro2).sqrt();
        cf[(0.0) as usize] = (xsm / ro);
        sf[(0.0) as usize] = (y / ro);
        cf[(1.0) as usize] = ((cf[(0.0) as usize]).powf(2.0) - (sf[(0.0) as usize]).powf(2.0));
        sf[(1.0) as usize] = ((2.0 * sf[(0.0) as usize]) * cf[(0.0) as usize]);
        cf[(2.0) as usize] =
            ((cf[(1.0) as usize] * cf[(0.0) as usize]) - (sf[(1.0) as usize] * sf[(0.0) as usize]));
        sf[(2.0) as usize] =
            ((sf[(1.0) as usize] * cf[(0.0) as usize]) + (cf[(1.0) as usize] * sf[(0.0) as usize]));
        cf[(3.0) as usize] =
            ((cf[(2.0) as usize] * cf[(0.0) as usize]) - (sf[(2.0) as usize] * sf[(0.0) as usize]));
        sf[(3.0) as usize] =
            ((sf[(2.0) as usize] * cf[(0.0) as usize]) + (cf[(2.0) as usize] * sf[(0.0) as usize]));
        cf[(4.0) as usize] =
            ((cf[(3.0) as usize] * cf[(0.0) as usize]) - (sf[(3.0) as usize] * sf[(0.0) as usize]));
        sf[(4.0) as usize] =
            ((sf[(3.0) as usize] * cf[(0.0) as usize]) + (cf[(3.0) as usize] * sf[(0.0) as usize]));
        r2 = (ro2 + (zsm).powf(2.0));
        r = (r2).sqrt();
        c = (zsm / r);
        s = (ro / r);
        ch = (0.5 * (1.0 + c)).sqrt();
        sh = (0.5 * (1.0 - c)).sqrt();
        tnh = (sh / ch);
        cnh = (1.0 / tnh);
        for m_index in 0..(5.0) as usize {
            m = m_index as f64;
            m1 = (m + 1.0);
            bt = (((m1 * cf[(m) as usize]) / (r * s)) * ((tnh).powf(m1) + (cnh).powf(m1)));
            bf = (((((-0.5) * m1) * sf[(m) as usize]) / r)
                * (((tnh).powf(m) / (ch).powf(2.0)) - ((cnh).powf(m) / (sh).powf(2.0))));
            bxsm = (((bt * c) * cf[(0.0) as usize]) - (bf * sf[(0.0) as usize]));
            by = (((bt * c) * sf[(0.0) as usize]) + (bf * cf[(0.0) as usize]));
            bzsm = ((-bt) * s);
            d[(0.0) as usize][(m) as usize] = ((bxsm * cps) + (bzsm * sps));
            d[(1.0) as usize][(m) as usize] = by;
            d[(2.0) as usize][(m) as usize] = (((-bxsm) * sps) + (bzsm * cps));
        }
        xsm = ((x * cps) - (z * sps));
        zsm = ((z * cps) + (x * sps));
        for i_index in 0..(9.0) as usize {
            i = i_index as f64;
            if (((i == 2.0) || (i == 4.0)) || (i == 5.0)) {
                xd = (self.xx2[(i) as usize] * self.scalein);
                yd = (self.yy2[(i) as usize] * self.scalein);
            } else {
                xd = (self.xx2[(i) as usize] * self.scaleout);
                yd = (self.yy2[(i) as usize] * self.scaleout);
            }
            zd = self.zz2[(i) as usize];
            let unpack_2 = self.dipxyz((xsm - xd), (y - yd), (zsm - zd));
            bx1x = unpack_2.0;
            by1x = unpack_2.1;
            bz1x = unpack_2.2;
            bx1y = unpack_2.3;
            by1y = unpack_2.4;
            bz1y = unpack_2.5;
            bx1z = unpack_2.6;
            by1z = unpack_2.7;
            bz1z = unpack_2.8;
            let unpack_3 = self.dipxyz((xsm - xd), (y + yd), (zsm - zd));
            bx2x = unpack_3.0;
            by2x = unpack_3.1;
            bz2x = unpack_3.2;
            bx2y = unpack_3.3;
            by2y = unpack_3.4;
            bz2y = unpack_3.5;
            bx2z = unpack_3.6;
            by2z = unpack_3.7;
            bz2z = unpack_3.8;
            let unpack_4 = self.dipxyz((xsm - xd), (y - yd), (zsm + zd));
            bx3x = unpack_4.0;
            by3x = unpack_4.1;
            bz3x = unpack_4.2;
            bx3y = unpack_4.3;
            by3y = unpack_4.4;
            bz3y = unpack_4.5;
            bx3z = unpack_4.6;
            by3z = unpack_4.7;
            bz3z = unpack_4.8;
            let unpack_5 = self.dipxyz((xsm - xd), (y + yd), (zsm + zd));
            bx4x = unpack_5.0;
            by4x = unpack_5.1;
            bz4x = unpack_5.2;
            bx4y = unpack_5.3;
            by4y = unpack_5.4;
            bz4y = unpack_5.5;
            bx4z = unpack_5.6;
            by4z = unpack_5.7;
            bz4z = unpack_5.8;
            ix = ((i * 3.0) + 5.0);
            iy = (ix + 1.0);
            iz = (iy + 1.0);
            d[(0.0) as usize][(ix) as usize] =
                (((((bx1x + bx2x) - bx3x) - bx4x) * cps) + ((((bz1x + bz2x) - bz3x) - bz4x) * sps));
            d[(1.0) as usize][(ix) as usize] = (((by1x + by2x) - by3x) - by4x);
            d[(2.0) as usize][(ix) as usize] =
                (((((bz1x + bz2x) - bz3x) - bz4x) * cps) - ((((bx1x + bx2x) - bx3x) - bx4x) * sps));
            d[(0.0) as usize][(iy) as usize] =
                (((((bx1y - bx2y) - bx3y) + bx4y) * cps) + ((((bz1y - bz2y) - bz3y) + bz4y) * sps));
            d[(1.0) as usize][(iy) as usize] = (((by1y - by2y) - by3y) + by4y);
            d[(2.0) as usize][(iy) as usize] =
                (((((bz1y - bz2y) - bz3y) + bz4y) * cps) - ((((bx1y - bx2y) - bx3y) + bx4y) * sps));
            d[(0.0) as usize][(iz) as usize] =
                (((((bx1z + bx2z) + bx3z) + bx4z) * cps) + ((((bz1z + bz2z) + bz3z) + bz4z) * sps));
            d[(1.0) as usize][(iz) as usize] = (((by1z + by2z) + by3z) + by4z);
            d[(2.0) as usize][(iz) as usize] =
                (((((bz1z + bz2z) + bz3z) + bz4z) * cps) - ((((bx1z + bx2z) + bx3z) + bx4z) * sps));
            ix = (ix + 27.0);
            iy = (iy + 27.0);
            iz = (iz + 27.0);
            d[(0.0) as usize][(ix) as usize] = (sps
                * (((((bx1x + bx2x) + bx3x) + bx4x) * cps)
                    + ((((bz1x + bz2x) + bz3x) + bz4x) * sps)));
            d[(1.0) as usize][(ix) as usize] = (sps * (((by1x + by2x) + by3x) + by4x));
            d[(2.0) as usize][(ix) as usize] = (sps
                * (((((bz1x + bz2x) + bz3x) + bz4x) * cps)
                    - ((((bx1x + bx2x) + bx3x) + bx4x) * sps)));
            d[(0.0) as usize][(iy) as usize] = (sps
                * (((((bx1y - bx2y) + bx3y) - bx4y) * cps)
                    + ((((bz1y - bz2y) + bz3y) - bz4y) * sps)));
            d[(1.0) as usize][(iy) as usize] = (sps * (((by1y - by2y) + by3y) - by4y));
            d[(2.0) as usize][(iy) as usize] = (sps
                * (((((bz1y - bz2y) + bz3y) - bz4y) * cps)
                    - ((((bx1y - bx2y) + bx3y) - bx4y) * sps)));
            d[(0.0) as usize][(iz) as usize] = (sps
                * (((((bx1z + bx2z) - bx3z) - bx4z) * cps)
                    + ((((bz1z + bz2z) - bz3z) - bz4z) * sps)));
            d[(1.0) as usize][(iz) as usize] = (sps * (((by1z + by2z) - by3z) - by4z));
            d[(2.0) as usize][(iz) as usize] = (sps
                * (((((bz1z + bz2z) - bz3z) - bz4z) * cps)
                    - ((((bx1z + bx2z) - bx3z) - bx4z) * sps)));
        }
        for i_index in 0..(5.0) as usize {
            i = i_index as f64;
            zd = self.zz2[(i + 9.0) as usize];
            let unpack_6 = self.dipxyz(xsm, y, (zsm - zd));
            bx1x = unpack_6.0;
            by1x = unpack_6.1;
            bz1x = unpack_6.2;
            bx1y = unpack_6.3;
            by1y = unpack_6.4;
            bz1y = unpack_6.5;
            bx1z = unpack_6.6;
            by1z = unpack_6.7;
            bz1z = unpack_6.8;
            let unpack_7 = self.dipxyz(xsm, y, (zsm + zd));
            bx2x = unpack_7.0;
            by2x = unpack_7.1;
            bz2x = unpack_7.2;
            bx2y = unpack_7.3;
            by2y = unpack_7.4;
            bz2y = unpack_7.5;
            bx2z = unpack_7.6;
            by2z = unpack_7.7;
            bz2z = unpack_7.8;
            ix = (59.0 + (i * 2.0));
            iz = (ix + 1.0);
            d[(0.0) as usize][(ix) as usize] = (((bx1x - bx2x) * cps) + ((bz1x - bz2x) * sps));
            d[(1.0) as usize][(ix) as usize] = (by1x - by2x);
            d[(2.0) as usize][(ix) as usize] = (((bz1x - bz2x) * cps) - ((bx1x - bx2x) * sps));
            d[(0.0) as usize][(iz) as usize] = (((bx1z + bx2z) * cps) + ((bz1z + bz2z) * sps));
            d[(1.0) as usize][(iz) as usize] = (by1z + by2z);
            d[(2.0) as usize][(iz) as usize] = (((bz1z + bz2z) * cps) - ((bx1z + bx2z) * sps));
            ix = (ix + 10.0);
            iz = (iz + 10.0);
            d[(0.0) as usize][(ix) as usize] =
                (sps * (((bx1x + bx2x) * cps) + ((bz1x + bz2x) * sps)));
            d[(1.0) as usize][(ix) as usize] = (sps * (by1x + by2x));
            d[(2.0) as usize][(ix) as usize] =
                (sps * (((bz1x + bz2x) * cps) - ((bx1x + bx2x) * sps)));
            d[(0.0) as usize][(iz) as usize] =
                (sps * (((bx1z - bx2z) * cps) + ((bz1z - bz2z) * sps)));
            d[(1.0) as usize][(iz) as usize] = (sps * (by1z - by2z));
            d[(2.0) as usize][(iz) as usize] =
                (sps * (((bz1z - bz2z) * cps) - ((bx1z - bx2z) * sps)));
        }
        return d;
    }

    fn birk1shld(&mut self, mut ps: f64, mut x: f64, mut y: f64, mut z: f64) -> (f64, f64, f64) {
        let mut a: [f64; 80] = [f64::NAN; 80];
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut cps: f64 = f64::NAN;
        let mut cypi: f64 = f64::NAN;
        let mut cyqi: f64 = f64::NAN;
        let mut czrk: f64 = f64::NAN;
        let mut czsk: f64 = f64::NAN;
        let mut epr: f64 = f64::NAN;
        let mut eqs: f64 = f64::NAN;
        let mut hx: f64 = f64::NAN;
        let mut hy: f64 = f64::NAN;
        let mut hz: f64 = f64::NAN;
        let mut i: f64 = f64::NAN;
        let mut k: f64 = f64::NAN;
        let mut l: f64 = f64::NAN;
        let mut m: f64 = f64::NAN;
        let mut n: f64 = f64::NAN;
        let mut p1: [f64; 4] = [f64::NAN; 4];
        let mut q1: [f64; 4] = [f64::NAN; 4];
        let mut r1: [f64; 4] = [f64::NAN; 4];
        let mut rp: [f64; 4] = [f64::NAN; 4];
        let mut rq: [f64; 4] = [f64::NAN; 4];
        let mut rr: [f64; 4] = [f64::NAN; 4];
        let mut rs: [f64; 4] = [f64::NAN; 4];
        let mut s1: [f64; 4] = [f64::NAN; 4];
        let mut s3ps: f64 = f64::NAN;
        let mut sps: f64 = f64::NAN;
        let mut sqpr: f64 = f64::NAN;
        let mut sqqs: f64 = f64::NAN;
        let mut sypi: f64 = f64::NAN;
        let mut syqi: f64 = f64::NAN;
        let mut szrk: f64 = f64::NAN;
        let mut szsk: f64 = f64::NAN;
        a = [
            1.174198045,
            (-1.463820502),
            4.840161537,
            (-3.674506864),
            82.18368896,
            (-94.94071588),
            (-4122.331796),
            4670.278676,
            (-21.54975037),
            26.72661293,
            (-72.81365728),
            44.09887902,
            40.08073706,
            (-51.2356351),
            1955.348537,
            (-1940.97155),
            794.0496433,
            (-982.2441344),
            1889.837171,
            (-558.9779727),
            (-1260.543238),
            1260.063802,
            (-293.5942373),
            344.7250789,
            (-773.7002492),
            957.0094135,
            (-1824.143669),
            520.7994379,
            1192.484774,
            (-1192.184565),
            89.15537624,
            (-98.52042999),
            (-0.08168777675),
            0.04255969908,
            0.3155237661,
            (-0.3841755213),
            2.494553332,
            (-0.06571440817),
            (-2.76566131),
            0.4331001908,
            0.1099181537,
            (-0.0615412698),
            (-0.325864926),
            0.6698439193,
            (-5.542735524),
            0.1604203535,
            5.854456934,
            (-0.8323632049),
            3.732608869,
            (-3.130002153),
            107.0972607,
            (-32.28483411),
            (-115.2389298),
            54.4506436,
            (-0.582685332),
            (-3.582482231),
            (-4.046544561),
            3.311978102,
            (-104.0839563),
            30.26401293,
            97.29109008,
            (-50.62370872),
            (-296.3734955),
            127.7872523,
            5.303648988,
            10.40368955,
            69.65230348,
            466.5099509,
            1.645049286,
            3.82583819,
            11.66675599,
            558.9781177,
            1.826531343,
            2.066018073,
            25.40971369,
            990.2795225,
            2.319489258,
            4.555148484,
            9.691185703,
            591.8280358,
        ];
        p1 = [a[64], a[65], a[66], a[67]];
        r1 = [a[68], a[69], a[70], a[71]];
        q1 = [a[72], a[73], a[74], a[75]];
        s1 = [a[76], a[77], a[78], a[79]];
        rp = [(1.0 / p1[0]), (1.0 / p1[1]), (1.0 / p1[2]), (1.0 / p1[3])];
        rr = [(1.0 / r1[0]), (1.0 / r1[1]), (1.0 / r1[2]), (1.0 / r1[3])];
        rq = [(1.0 / q1[0]), (1.0 / q1[1]), (1.0 / q1[2]), (1.0 / q1[3])];
        rs = [(1.0 / s1[0]), (1.0 / s1[1]), (1.0 / s1[2]), (1.0 / s1[3])];
        let unpack_1 = [0.0; 3];
        bx = unpack_1[0];
        by = unpack_1[1];
        bz = unpack_1[2];
        cps = (ps).cos();
        sps = (ps).sin();
        s3ps = ((4.0 * (cps).powf(2.0)) - 1.0);
        l = 0.0;
        for m_index in 0..(2.0) as usize {
            m = m_index as f64;
            for i_index in 0..(4.0) as usize {
                i = i_index as f64;
                cypi = (y * rp[(i) as usize]).cos();
                cyqi = (y * rq[(i) as usize]).cos();
                sypi = (y * rp[(i) as usize]).sin();
                syqi = (y * rq[(i) as usize]).sin();
                for k_index in 0..(4.0) as usize {
                    k = k_index as f64;
                    szrk = (z * rr[(k) as usize]).sin();
                    czsk = (z * rs[(k) as usize]).cos();
                    czrk = (z * rr[(k) as usize]).cos();
                    szsk = (z * rs[(k) as usize]).sin();
                    sqpr = ((rp[(i) as usize]).powf(2.0) + (rr[(k) as usize]).powf(2.0)).sqrt();
                    sqqs = ((rq[(i) as usize]).powf(2.0) + (rs[(k) as usize]).powf(2.0)).sqrt();
                    epr = (x * sqpr).exp();
                    eqs = (x * sqqs).exp();
                    for n_index in 0..(2.0) as usize {
                        n = n_index as f64;
                        if (m == 0.0) {
                            if (n == 0.0) {
                                hx = ((((-sqpr) * epr) * cypi) * szrk);
                                hy = (((rp[(i) as usize] * epr) * sypi) * szrk);
                                hz = ((((-rr[(k) as usize]) * epr) * cypi) * czrk);
                            } else {
                                hx = (hx * cps);
                                hy = (hy * cps);
                                hz = (hz * cps);
                            }
                        } else {
                            if (n == 0.0) {
                                hx = (((((-sps) * sqqs) * eqs) * cyqi) * czsk);
                                hy = ((((sps * rq[(i) as usize]) * eqs) * syqi) * czsk);
                                hz = ((((sps * rs[(k) as usize]) * eqs) * cyqi) * szsk);
                            } else {
                                hx = (hx * s3ps);
                                hy = (hy * s3ps);
                                hz = (hz * s3ps);
                            }
                        }
                        bx = (bx + (a[(l) as usize] * hx));
                        by = (by + (a[(l) as usize] * hy));
                        bz = (bz + (a[(l) as usize] * hz));
                        l = (l + 1.0);
                    }
                }
            }
        }
        return (bx, by, bz);
    }

    fn birk2tot_02(&mut self, mut ps: f64, mut x: f64, mut y: f64, mut z: f64) -> (f64, f64, f64) {
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut hx: f64 = f64::NAN;
        let mut hy: f64 = f64::NAN;
        let mut hz: f64 = f64::NAN;
        let mut wx: f64 = f64::NAN;
        let mut wy: f64 = f64::NAN;
        let mut wz: f64 = f64::NAN;
        let unpack_1 = self.birk2shl(x, y, z, ps);
        wx = unpack_1.0;
        wy = unpack_1.1;
        wz = unpack_1.2;
        let unpack_2 = self.r2_birk(x, y, z, ps);
        hx = unpack_2.0;
        hy = unpack_2.1;
        hz = unpack_2.2;
        bx = (wx + hx);
        by = (wy + hy);
        bz = (wz + hz);
        return (bx, by, bz);
    }

    fn birk2shl(&mut self, mut x: f64, mut y: f64, mut z: f64, mut ps: f64) -> (f64, f64, f64) {
        let mut a: [f64; 24] = [f64::NAN; 24];
        let mut cps: f64 = f64::NAN;
        let mut cypi: f64 = f64::NAN;
        let mut cyqi: f64 = f64::NAN;
        let mut czrk: f64 = f64::NAN;
        let mut czsk: f64 = f64::NAN;
        let mut dx: f64 = f64::NAN;
        let mut dy: f64 = f64::NAN;
        let mut dz: f64 = f64::NAN;
        let mut epr: f64 = f64::NAN;
        let mut eqs: f64 = f64::NAN;
        let mut hx: f64 = f64::NAN;
        let mut hy: f64 = f64::NAN;
        let mut hz: f64 = f64::NAN;
        let mut i: f64 = f64::NAN;
        let mut k: f64 = f64::NAN;
        let mut l: f64 = f64::NAN;
        let mut m: f64 = f64::NAN;
        let mut n: f64 = f64::NAN;
        let mut p: [f64; 2] = [f64::NAN; 2];
        let mut q: [f64; 2] = [f64::NAN; 2];
        let mut r: [f64; 2] = [f64::NAN; 2];
        let mut s: [f64; 2] = [f64::NAN; 2];
        let mut s3ps: f64 = f64::NAN;
        let mut sps: f64 = f64::NAN;
        let mut sqpr: f64 = f64::NAN;
        let mut sqqs: f64 = f64::NAN;
        let mut sypi: f64 = f64::NAN;
        let mut syqi: f64 = f64::NAN;
        let mut szrk: f64 = f64::NAN;
        let mut szsk: f64 = f64::NAN;
        a = [
            (-111.6371348),
            124.5402702,
            110.3735178,
            (-122.0095905),
            111.9448247,
            (-129.1957743),
            (-110.7586562),
            126.5649012,
            (-0.7865034384),
            (-0.2483462721),
            0.8026023894,
            0.2531397188,
            10.72890902,
            0.8483902118,
            (-10.96884315),
            (-0.8583297219),
            13.85650567,
            14.905545,
            10.21914434,
            10.09021632,
            6.34038246,
            14.40432686,
            12.71023437,
            12.83966657,
        ];
        p = [a[16], a[17]];
        r = [a[18], a[19]];
        q = [a[20], a[21]];
        s = [a[22], a[23]];
        cps = (ps).cos();
        sps = (ps).sin();
        s3ps = ((4.0 * (cps).powf(2.0)) - 1.0);
        let unpack_1 = [0.0; 3];
        hx = unpack_1[0];
        hy = unpack_1[1];
        hz = unpack_1[2];
        l = 0.0;
        for m_index in 0..(2.0) as usize {
            m = m_index as f64;
            for i_index in 0..(2.0) as usize {
                i = i_index as f64;
                cypi = (y / p[(i) as usize]).cos();
                cyqi = (y / q[(i) as usize]).cos();
                sypi = (y / p[(i) as usize]).sin();
                syqi = (y / q[(i) as usize]).sin();
                for k_index in 0..(2.0) as usize {
                    k = k_index as f64;
                    szrk = (z / r[(k) as usize]).sin();
                    czsk = (z / s[(k) as usize]).cos();
                    czrk = (z / r[(k) as usize]).cos();
                    szsk = (z / s[(k) as usize]).sin();
                    sqpr = ((1.0 / (p[(i) as usize]).powf(2.0))
                        + (1.0 / (r[(k) as usize]).powf(2.0)))
                    .sqrt();
                    sqqs = ((1.0 / (q[(i) as usize]).powf(2.0))
                        + (1.0 / (s[(k) as usize]).powf(2.0)))
                    .sqrt();
                    epr = (x * sqpr).exp();
                    eqs = (x * sqqs).exp();
                    for n_index in 0..(2.0) as usize {
                        n = n_index as f64;
                        if (m == 0.0) {
                            if (n == 0.0) {
                                dx = ((((-sqpr) * epr) * cypi) * szrk);
                                dy = (((epr / p[(i) as usize]) * sypi) * szrk);
                                dz = ((((-epr) / r[(k) as usize]) * cypi) * czrk);
                                hx = (hx + (a[(l) as usize] * dx));
                                hy = (hy + (a[(l) as usize] * dy));
                                hz = (hz + (a[(l) as usize] * dz));
                            } else {
                                dx = (dx * cps);
                                dy = (dy * cps);
                                dz = (dz * cps);
                                hx = (hx + (a[(l) as usize] * dx));
                                hy = (hy + (a[(l) as usize] * dy));
                                hz = (hz + (a[(l) as usize] * dz));
                            }
                        } else {
                            if (n == 0.0) {
                                dx = (((((-sps) * sqqs) * eqs) * cyqi) * czsk);
                                dy = ((((sps * eqs) / q[(i) as usize]) * syqi) * czsk);
                                dz = ((((sps * eqs) / s[(k) as usize]) * cyqi) * szsk);
                                hx = (hx + (a[(l) as usize] * dx));
                                hy = (hy + (a[(l) as usize] * dy));
                                hz = (hz + (a[(l) as usize] * dz));
                            } else {
                                dx = (dx * s3ps);
                                dy = (dy * s3ps);
                                dz = (dz * s3ps);
                                hx = (hx + (a[(l) as usize] * dx));
                                hy = (hy + (a[(l) as usize] * dy));
                                hz = (hz + (a[(l) as usize] * dz));
                            }
                        }
                        l += 1.0;
                    }
                }
            }
        }
        return (hx, hy, hz);
    }

    fn r2_birk(&mut self, mut x: f64, mut y: f64, mut z: f64, mut ps: f64) -> (f64, f64, f64) {
        let mut bx: f64 = f64::NAN;
        let mut bxsm: f64 = f64::NAN;
        let mut bxsm1: f64 = f64::NAN;
        let mut bxsm2: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut by1: f64 = f64::NAN;
        let mut by2: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut bzsm: f64 = f64::NAN;
        let mut bzsm1: f64 = f64::NAN;
        let mut bzsm2: f64 = f64::NAN;
        let mut cps: f64 = f64::NAN;
        let mut delarg: f64 = f64::NAN;
        let mut delarg1: f64 = f64::NAN;
        let mut f1: f64 = f64::NAN;
        let mut f2: f64 = f64::NAN;
        let mut psi: f64 = f64::NAN;
        let mut sps: f64 = f64::NAN;
        let mut xks: f64 = f64::NAN;
        let mut xsm: f64 = f64::NAN;
        let mut zsm: f64 = f64::NAN;
        let unpack_1 = (0.03, 0.015);
        delarg = unpack_1.0;
        delarg1 = unpack_1.1;
        psi = ps;
        cps = (ps).cos();
        sps = (ps).sin();
        xsm = ((x * cps) - (z * sps));
        zsm = ((z * cps) + (x * sps));
        xks = self.xksi(xsm, y, zsm);
        if (xks < (-(delarg + delarg1))) {
            let unpack_2 = {
                let vector = self.r2outer(xsm, y, zsm);
                let factor = (-0.02);
                (vector.0 * factor, vector.1 * factor, vector.2 * factor)
            };
            bxsm = unpack_2.0;
            by = unpack_2.1;
            bzsm = unpack_2.2;
        } else {
            if (xks < ((-delarg) + delarg1)) {
                f2 = ((-0.02) * self.tksi(xks, (-delarg), delarg1));
                f1 = ((-0.02) - f2);
                let unpack_3 = {
                    let vector = self.r2outer(xsm, y, zsm);
                    let factor = f1;
                    (vector.0 * factor, vector.1 * factor, vector.2 * factor)
                };
                bxsm1 = unpack_3.0;
                by1 = unpack_3.1;
                bzsm1 = unpack_3.2;
                let unpack_4 = {
                    let vector = self.r2sheet(xsm, y, zsm);
                    let factor = f2;
                    (vector.0 * factor, vector.1 * factor, vector.2 * factor)
                };
                bxsm2 = unpack_4.0;
                by2 = unpack_4.1;
                bzsm2 = unpack_4.2;
                bxsm = (bxsm1 + bxsm2);
                by = (by1 + by2);
                bzsm = (bzsm1 + bzsm2);
            } else {
                if (xks < (delarg - delarg1)) {
                    let unpack_5 = {
                        let vector = self.r2sheet(xsm, y, zsm);
                        let factor = (-0.02);
                        (vector.0 * factor, vector.1 * factor, vector.2 * factor)
                    };
                    bxsm = unpack_5.0;
                    by = unpack_5.1;
                    bzsm = unpack_5.2;
                } else {
                    if (xks < (delarg + delarg1)) {
                        f1 = ((-0.02) * self.tksi(xks, delarg, delarg1));
                        f2 = ((-0.02) - f1);
                        let unpack_6 = {
                            let vector = self.r2inner(xsm, y, zsm);
                            let factor = f1;
                            (vector.0 * factor, vector.1 * factor, vector.2 * factor)
                        };
                        bxsm1 = unpack_6.0;
                        by1 = unpack_6.1;
                        bzsm1 = unpack_6.2;
                        let unpack_7 = {
                            let vector = self.r2sheet(xsm, y, zsm);
                            let factor = f2;
                            (vector.0 * factor, vector.1 * factor, vector.2 * factor)
                        };
                        bxsm2 = unpack_7.0;
                        by2 = unpack_7.1;
                        bzsm2 = unpack_7.2;
                        bxsm = (bxsm1 + bxsm2);
                        by = (by1 + by2);
                        bzsm = (bzsm1 + bzsm2);
                    } else {
                        let unpack_8 = {
                            let vector = self.r2inner(xsm, y, zsm);
                            let factor = (-0.02);
                            (vector.0 * factor, vector.1 * factor, vector.2 * factor)
                        };
                        bxsm = unpack_8.0;
                        by = unpack_8.1;
                        bzsm = unpack_8.2;
                    }
                }
            }
        }
        bx = ((bxsm * cps) + (bzsm * sps));
        bz = ((bzsm * cps) - (bxsm * sps));
        return (bx, by, bz);
    }

    fn xksi(&mut self, mut x: f64, mut y: f64, mut z: f64) -> f64 {
        let mut a11a12: f64 = f64::NAN;
        let mut a21a22: f64 = f64::NAN;
        let mut a41a42: f64 = f64::NAN;
        let mut a51a52: f64 = f64::NAN;
        let mut a61a62: f64 = f64::NAN;
        let mut alpha: f64 = f64::NAN;
        let mut b11b12: f64 = f64::NAN;
        let mut b21b22: f64 = f64::NAN;
        let mut c61c62: f64 = f64::NAN;
        let mut c71c72: f64 = f64::NAN;
        let mut dr: f64 = f64::NAN;
        let mut dr2: f64 = f64::NAN;
        let mut dteta: f64 = f64::NAN;
        let mut f: f64 = f64::NAN;
        let mut fchsg2: f64 = f64::NAN;
        let mut fgh: f64 = f64::NAN;
        let mut fgh32: f64 = f64::NAN;
        let mut g: f64 = f64::NAN;
        let mut g2: f64 = f64::NAN;
        let mut h: f64 = f64::NAN;
        let mut phi: f64 = f64::NAN;
        let mut pr: f64 = f64::NAN;
        let mut r: f64 = f64::NAN;
        let mut r0: f64 = f64::NAN;
        let mut r2: f64 = f64::NAN;
        let mut sqfchsg2: f64 = f64::NAN;
        let mut theta: f64 = f64::NAN;
        let mut tnoon: f64 = f64::NAN;
        let mut x2: f64 = f64::NAN;
        let mut xksi: f64 = f64::NAN;
        let mut xr: f64 = f64::NAN;
        let mut xy: f64 = f64::NAN;
        let mut y2: f64 = f64::NAN;
        let mut yr: f64 = f64::NAN;
        let mut z2: f64 = f64::NAN;
        let mut zr: f64 = f64::NAN;
        let unpack_1 = (
            0.305662,
            (-0.383593),
            0.2677733,
            (-0.097656),
            (-0.636034),
            (-0.359862),
            0.424706,
            (-0.126366),
            0.292578,
            1.21563,
            7.50937,
        );
        a11a12 = unpack_1.0;
        a21a22 = unpack_1.1;
        a41a42 = unpack_1.2;
        a51a52 = unpack_1.3;
        a61a62 = unpack_1.4;
        b11b12 = unpack_1.5;
        b21b22 = unpack_1.6;
        c61c62 = unpack_1.7;
        c71c72 = unpack_1.8;
        r0 = unpack_1.9;
        dr = unpack_1.10;
        let unpack_2 = (0.3665191, 0.09599309);
        tnoon = unpack_2.0;
        dteta = unpack_2.1;
        dr2 = (dr * dr);
        x2 = (x * x);
        y2 = (y * y);
        z2 = (z * z);
        xy = (x * y);
        r2 = ((x2 + y2) + z2);
        r = (r2).sqrt();
        xr = (x / r);
        yr = (y / r);
        zr = (z / r);
        if (r < r0) {
            pr = 0.0;
        } else {
            pr = (((r - r0).powf(2.0) + dr2).sqrt() - dr);
        }
        f = (x
            + (pr
                * ((((a11a12 + (a21a22 * xr)) + ((a41a42 * xr) * xr)) + ((a51a52 * yr) * yr))
                    + ((a61a62 * zr) * zr))));
        g = (y + (pr * ((b11b12 * yr) + ((b21b22 * xr) * yr))));
        h = (z + (pr * ((c61c62 * zr) + ((c71c72 * xr) * zr))));
        g2 = (g * g);
        fgh = (((f).powf(2.0) + g2) + (h).powf(2.0));
        fgh32 = ((fgh).sqrt()).powf(3.0);
        fchsg2 = ((f).powf(2.0) + g2);
        if (fchsg2 < 1e-05) {
            xksi = (-1.0);
        } else {
            sqfchsg2 = (fchsg2).sqrt();
            alpha = (fchsg2 / fgh32);
            theta = (tnoon + ((0.5 * dteta) * (1.0 - (f / sqfchsg2))));
            phi = ((theta).sin()).powf(2.0);
            xksi = (alpha - phi);
        }
        return xksi;
    }

    fn tksi(&mut self, mut xksi: f64, mut xks0: f64, mut dxksi: f64) -> f64 {
        let mut br3: f64 = f64::NAN;
        let mut tdz3: f64 = f64::NAN;
        let mut tksii: f64 = f64::NAN;
        tdz3 = (2.0 * (dxksi).powf(3.0));
        if ((xksi - xks0) < (-dxksi)) {
            tksii = 0.0;
        } else {
            if (xksi < xks0) {
                br3 = ((xksi - xks0) + dxksi).powf(3.0);
                tksii = ((1.5 * br3) / (tdz3 + br3));
            } else {
                if ((xksi - xks0) < dxksi) {
                    br3 = ((xksi - xks0) - dxksi).powf(3.0);
                    tksii = (1.0 + ((1.5 * br3) / (tdz3 - br3)));
                } else {
                    if ((xksi - xks0) >= dxksi) {
                        tksii = 1.0;
                    } else {
                        return f64::NAN;
                    }
                }
            }
        }
        return tksii;
    }

    fn fexp(&mut self, mut s: f64, mut a: f64) -> f64 {
        if (a < 0.0) {
            return (((((-2.0) * a) * std::f64::consts::E).sqrt() * s) * ((a * s) * s).exp());
        } else {
            return (s * (a * ((s * s) - 1.0)).exp());
        }
    }

    fn fexp1(&mut self, mut s: f64, mut a: f64) -> f64 {
        if (a <= 0.0) {
            return ((a * s) * s).exp();
        } else {
            return (a * ((s * s) - 1.0)).exp();
        }
    }

    fn r2outer(&mut self, mut x: f64, mut y: f64, mut z: f64) -> (f64, f64, f64) {
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut dbx1: f64 = f64::NAN;
        let mut dbx2: f64 = f64::NAN;
        let mut dbx3: f64 = f64::NAN;
        let mut dbx4: f64 = f64::NAN;
        let mut dbx5: f64 = f64::NAN;
        let mut dby1: f64 = f64::NAN;
        let mut dby2: f64 = f64::NAN;
        let mut dby3: f64 = f64::NAN;
        let mut dby4: f64 = f64::NAN;
        let mut dby5: f64 = f64::NAN;
        let mut dbz1: f64 = f64::NAN;
        let mut dbz2: f64 = f64::NAN;
        let mut dbz3: f64 = f64::NAN;
        let mut dbz4: f64 = f64::NAN;
        let mut dbz5: f64 = f64::NAN;
        let mut pl1: f64 = f64::NAN;
        let mut pl2: f64 = f64::NAN;
        let mut pl3: f64 = f64::NAN;
        let mut pl4: f64 = f64::NAN;
        let mut pl5: f64 = f64::NAN;
        let mut pn1: f64 = f64::NAN;
        let mut pn10: f64 = f64::NAN;
        let mut pn11: f64 = f64::NAN;
        let mut pn12: f64 = f64::NAN;
        let mut pn13: f64 = f64::NAN;
        let mut pn14: f64 = f64::NAN;
        let mut pn15: f64 = f64::NAN;
        let mut pn16: f64 = f64::NAN;
        let mut pn17: f64 = f64::NAN;
        let mut pn2: f64 = f64::NAN;
        let mut pn3: f64 = f64::NAN;
        let mut pn4: f64 = f64::NAN;
        let mut pn5: f64 = f64::NAN;
        let mut pn6: f64 = f64::NAN;
        let mut pn7: f64 = f64::NAN;
        let mut pn8: f64 = f64::NAN;
        let mut pn9: f64 = f64::NAN;
        let unpack_1 = ((-34.105), (-2.00019), 628.639, 73.4847, 12.5162);
        pl1 = unpack_1.0;
        pl2 = unpack_1.1;
        pl3 = unpack_1.2;
        pl4 = unpack_1.3;
        pl5 = unpack_1.4;
        let unpack_2 = (
            0.55,
            0.694,
            0.0031,
            1.55,
            2.8,
            0.1375,
            (-0.7),
            0.2,
            0.9625,
            (-2.994),
            2.925,
            (-1.775),
            4.3,
            (-0.275),
            2.7,
            0.4312,
            1.55,
        );
        pn1 = unpack_2.0;
        pn2 = unpack_2.1;
        pn3 = unpack_2.2;
        pn4 = unpack_2.3;
        pn5 = unpack_2.4;
        pn6 = unpack_2.5;
        pn7 = unpack_2.6;
        pn8 = unpack_2.7;
        pn9 = unpack_2.8;
        pn10 = unpack_2.9;
        pn11 = unpack_2.10;
        pn12 = unpack_2.11;
        pn13 = unpack_2.12;
        pn14 = unpack_2.13;
        pn15 = unpack_2.14;
        pn16 = unpack_2.15;
        pn17 = unpack_2.16;
        let unpack_3 = self.crosslp(x, y, z, pn1, pn2, pn3);
        dbx1 = unpack_3.0;
        dby1 = unpack_3.1;
        dbz1 = unpack_3.2;
        let unpack_4 = self.crosslp(x, y, z, pn4, pn5, pn6);
        dbx2 = unpack_4.0;
        dby2 = unpack_4.1;
        dbz2 = unpack_4.2;
        let unpack_5 = self.crosslp(x, y, z, pn7, pn8, pn9);
        dbx3 = unpack_5.0;
        dby3 = unpack_5.1;
        dbz3 = unpack_5.2;
        let unpack_6 = self.circle((x - pn10), y, z, pn11);
        dbx4 = unpack_6.0;
        dby4 = unpack_6.1;
        dbz4 = unpack_6.2;
        let unpack_7 = self.loops4(x, y, z, pn12, pn13, pn14, pn15, pn16, pn17);
        dbx5 = unpack_7.0;
        dby5 = unpack_7.1;
        dbz5 = unpack_7.2;
        bx = (((((pl1 * dbx1) + (pl2 * dbx2)) + (pl3 * dbx3)) + (pl4 * dbx4)) + (pl5 * dbx5));
        by = (((((pl1 * dby1) + (pl2 * dby2)) + (pl3 * dby3)) + (pl4 * dby4)) + (pl5 * dby5));
        bz = (((((pl1 * dbz1) + (pl2 * dbz2)) + (pl3 * dbz3)) + (pl4 * dbz4)) + (pl5 * dbz5));
        return (bx, by, bz);
    }

    fn loops4(
        &mut self,
        mut x: f64,
        mut y: f64,
        mut z: f64,
        mut xc: f64,
        mut yc: f64,
        mut zc: f64,
        mut r: f64,
        mut theta: f64,
        mut phi: f64,
    ) -> (f64, f64, f64) {
        let mut bx: f64 = f64::NAN;
        let mut bx1: f64 = f64::NAN;
        let mut bx2: f64 = f64::NAN;
        let mut bx3: f64 = f64::NAN;
        let mut bx4: f64 = f64::NAN;
        let mut bxs: f64 = f64::NAN;
        let mut bxss: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut by1: f64 = f64::NAN;
        let mut by2: f64 = f64::NAN;
        let mut by3: f64 = f64::NAN;
        let mut by4: f64 = f64::NAN;
        let mut bys: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut bz1: f64 = f64::NAN;
        let mut bz2: f64 = f64::NAN;
        let mut bz3: f64 = f64::NAN;
        let mut bz4: f64 = f64::NAN;
        let mut bzss: f64 = f64::NAN;
        let mut cp: f64 = f64::NAN;
        let mut ct: f64 = f64::NAN;
        let mut sp: f64 = f64::NAN;
        let mut st: f64 = f64::NAN;
        let mut xs: f64 = f64::NAN;
        let mut xss: f64 = f64::NAN;
        let mut yss: f64 = f64::NAN;
        let mut zs: f64 = f64::NAN;
        let mut zss: f64 = f64::NAN;
        ct = (theta).cos();
        st = (theta).sin();
        cp = (phi).cos();
        sp = (phi).sin();
        xs = (((x - xc) * cp) + ((y - yc) * sp));
        yss = (((y - yc) * cp) - ((x - xc) * sp));
        zs = (z - zc);
        xss = ((xs * ct) - (zs * st));
        zss = ((zs * ct) + (xs * st));
        let unpack_1 = self.circle(xss, yss, zss, r);
        bxss = unpack_1.0;
        bys = unpack_1.1;
        bzss = unpack_1.2;
        bxs = ((bxss * ct) + (bzss * st));
        bz1 = ((bzss * ct) - (bxss * st));
        bx1 = ((bxs * cp) - (bys * sp));
        by1 = ((bxs * sp) + (bys * cp));
        xs = (((x - xc) * cp) - ((y + yc) * sp));
        yss = (((y + yc) * cp) + ((x - xc) * sp));
        zs = (z - zc);
        xss = ((xs * ct) - (zs * st));
        zss = ((zs * ct) + (xs * st));
        let unpack_2 = self.circle(xss, yss, zss, r);
        bxss = unpack_2.0;
        bys = unpack_2.1;
        bzss = unpack_2.2;
        bxs = ((bxss * ct) + (bzss * st));
        bz2 = ((bzss * ct) - (bxss * st));
        bx2 = ((bxs * cp) + (bys * sp));
        by2 = (((-bxs) * sp) + (bys * cp));
        xs = (((-(x - xc)) * cp) + ((y + yc) * sp));
        yss = (((-(y + yc)) * cp) - ((x - xc) * sp));
        zs = (z + zc);
        xss = ((xs * ct) - (zs * st));
        zss = ((zs * ct) + (xs * st));
        let unpack_3 = self.circle(xss, yss, zss, r);
        bxss = unpack_3.0;
        bys = unpack_3.1;
        bzss = unpack_3.2;
        bxs = ((bxss * ct) + (bzss * st));
        bz3 = ((bzss * ct) - (bxss * st));
        bx3 = (((-bxs) * cp) - (bys * sp));
        by3 = ((bxs * sp) - (bys * cp));
        xs = (((-(x - xc)) * cp) - ((y - yc) * sp));
        yss = (((-(y - yc)) * cp) + ((x - xc) * sp));
        zs = (z + zc);
        xss = ((xs * ct) - (zs * st));
        zss = ((zs * ct) + (xs * st));
        let unpack_4 = self.circle(xss, yss, zss, r);
        bxss = unpack_4.0;
        bys = unpack_4.1;
        bzss = unpack_4.2;
        bxs = ((bxss * ct) + (bzss * st));
        bz4 = ((bzss * ct) - (bxss * st));
        bx4 = (((-bxs) * cp) + (bys * sp));
        by4 = (((-bxs) * sp) - (bys * cp));
        bx = (((bx1 + bx2) + bx3) + bx4);
        by = (((by1 + by2) + by3) + by4);
        bz = (((bz1 + bz2) + bz3) + bz4);
        return (bx, by, bz);
    }

    fn r2sheet(&mut self, mut x: f64, mut y: f64, mut z: f64) -> (f64, f64, f64) {
        let mut a1: f64 = f64::NAN;
        let mut a10: f64 = f64::NAN;
        let mut a11: f64 = f64::NAN;
        let mut a12: f64 = f64::NAN;
        let mut a13: f64 = f64::NAN;
        let mut a14: f64 = f64::NAN;
        let mut a15: f64 = f64::NAN;
        let mut a16: f64 = f64::NAN;
        let mut a17: f64 = f64::NAN;
        let mut a18: f64 = f64::NAN;
        let mut a19: f64 = f64::NAN;
        let mut a2: f64 = f64::NAN;
        let mut a20: f64 = f64::NAN;
        let mut a21: f64 = f64::NAN;
        let mut a22: f64 = f64::NAN;
        let mut a23: f64 = f64::NAN;
        let mut a24: f64 = f64::NAN;
        let mut a25: f64 = f64::NAN;
        let mut a26: f64 = f64::NAN;
        let mut a27: f64 = f64::NAN;
        let mut a28: f64 = f64::NAN;
        let mut a29: f64 = f64::NAN;
        let mut a3: f64 = f64::NAN;
        let mut a30: f64 = f64::NAN;
        let mut a31: f64 = f64::NAN;
        let mut a32: f64 = f64::NAN;
        let mut a33: f64 = f64::NAN;
        let mut a34: f64 = f64::NAN;
        let mut a35: f64 = f64::NAN;
        let mut a36: f64 = f64::NAN;
        let mut a37: f64 = f64::NAN;
        let mut a38: f64 = f64::NAN;
        let mut a39: f64 = f64::NAN;
        let mut a4: f64 = f64::NAN;
        let mut a40: f64 = f64::NAN;
        let mut a41: f64 = f64::NAN;
        let mut a42: f64 = f64::NAN;
        let mut a43: f64 = f64::NAN;
        let mut a44: f64 = f64::NAN;
        let mut a45: f64 = f64::NAN;
        let mut a46: f64 = f64::NAN;
        let mut a47: f64 = f64::NAN;
        let mut a48: f64 = f64::NAN;
        let mut a49: f64 = f64::NAN;
        let mut a5: f64 = f64::NAN;
        let mut a50: f64 = f64::NAN;
        let mut a51: f64 = f64::NAN;
        let mut a52: f64 = f64::NAN;
        let mut a53: f64 = f64::NAN;
        let mut a54: f64 = f64::NAN;
        let mut a55: f64 = f64::NAN;
        let mut a56: f64 = f64::NAN;
        let mut a57: f64 = f64::NAN;
        let mut a58: f64 = f64::NAN;
        let mut a59: f64 = f64::NAN;
        let mut a6: f64 = f64::NAN;
        let mut a60: f64 = f64::NAN;
        let mut a61: f64 = f64::NAN;
        let mut a62: f64 = f64::NAN;
        let mut a63: f64 = f64::NAN;
        let mut a64: f64 = f64::NAN;
        let mut a65: f64 = f64::NAN;
        let mut a66: f64 = f64::NAN;
        let mut a67: f64 = f64::NAN;
        let mut a68: f64 = f64::NAN;
        let mut a69: f64 = f64::NAN;
        let mut a7: f64 = f64::NAN;
        let mut a70: f64 = f64::NAN;
        let mut a71: f64 = f64::NAN;
        let mut a72: f64 = f64::NAN;
        let mut a73: f64 = f64::NAN;
        let mut a74: f64 = f64::NAN;
        let mut a75: f64 = f64::NAN;
        let mut a76: f64 = f64::NAN;
        let mut a77: f64 = f64::NAN;
        let mut a78: f64 = f64::NAN;
        let mut a79: f64 = f64::NAN;
        let mut a8: f64 = f64::NAN;
        let mut a80: f64 = f64::NAN;
        let mut a9: f64 = f64::NAN;
        let mut b1: f64 = f64::NAN;
        let mut b10: f64 = f64::NAN;
        let mut b11: f64 = f64::NAN;
        let mut b12: f64 = f64::NAN;
        let mut b13: f64 = f64::NAN;
        let mut b14: f64 = f64::NAN;
        let mut b15: f64 = f64::NAN;
        let mut b16: f64 = f64::NAN;
        let mut b17: f64 = f64::NAN;
        let mut b18: f64 = f64::NAN;
        let mut b19: f64 = f64::NAN;
        let mut b2: f64 = f64::NAN;
        let mut b20: f64 = f64::NAN;
        let mut b21: f64 = f64::NAN;
        let mut b22: f64 = f64::NAN;
        let mut b23: f64 = f64::NAN;
        let mut b24: f64 = f64::NAN;
        let mut b25: f64 = f64::NAN;
        let mut b26: f64 = f64::NAN;
        let mut b27: f64 = f64::NAN;
        let mut b28: f64 = f64::NAN;
        let mut b29: f64 = f64::NAN;
        let mut b3: f64 = f64::NAN;
        let mut b30: f64 = f64::NAN;
        let mut b31: f64 = f64::NAN;
        let mut b32: f64 = f64::NAN;
        let mut b33: f64 = f64::NAN;
        let mut b34: f64 = f64::NAN;
        let mut b35: f64 = f64::NAN;
        let mut b36: f64 = f64::NAN;
        let mut b37: f64 = f64::NAN;
        let mut b38: f64 = f64::NAN;
        let mut b39: f64 = f64::NAN;
        let mut b4: f64 = f64::NAN;
        let mut b40: f64 = f64::NAN;
        let mut b41: f64 = f64::NAN;
        let mut b42: f64 = f64::NAN;
        let mut b43: f64 = f64::NAN;
        let mut b44: f64 = f64::NAN;
        let mut b45: f64 = f64::NAN;
        let mut b46: f64 = f64::NAN;
        let mut b47: f64 = f64::NAN;
        let mut b48: f64 = f64::NAN;
        let mut b49: f64 = f64::NAN;
        let mut b5: f64 = f64::NAN;
        let mut b50: f64 = f64::NAN;
        let mut b51: f64 = f64::NAN;
        let mut b52: f64 = f64::NAN;
        let mut b53: f64 = f64::NAN;
        let mut b54: f64 = f64::NAN;
        let mut b55: f64 = f64::NAN;
        let mut b56: f64 = f64::NAN;
        let mut b57: f64 = f64::NAN;
        let mut b58: f64 = f64::NAN;
        let mut b59: f64 = f64::NAN;
        let mut b6: f64 = f64::NAN;
        let mut b60: f64 = f64::NAN;
        let mut b61: f64 = f64::NAN;
        let mut b62: f64 = f64::NAN;
        let mut b63: f64 = f64::NAN;
        let mut b64: f64 = f64::NAN;
        let mut b65: f64 = f64::NAN;
        let mut b66: f64 = f64::NAN;
        let mut b67: f64 = f64::NAN;
        let mut b68: f64 = f64::NAN;
        let mut b69: f64 = f64::NAN;
        let mut b7: f64 = f64::NAN;
        let mut b70: f64 = f64::NAN;
        let mut b71: f64 = f64::NAN;
        let mut b72: f64 = f64::NAN;
        let mut b73: f64 = f64::NAN;
        let mut b74: f64 = f64::NAN;
        let mut b75: f64 = f64::NAN;
        let mut b76: f64 = f64::NAN;
        let mut b77: f64 = f64::NAN;
        let mut b78: f64 = f64::NAN;
        let mut b79: f64 = f64::NAN;
        let mut b8: f64 = f64::NAN;
        let mut b80: f64 = f64::NAN;
        let mut b9: f64 = f64::NAN;
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut c1: f64 = f64::NAN;
        let mut c10: f64 = f64::NAN;
        let mut c11: f64 = f64::NAN;
        let mut c12: f64 = f64::NAN;
        let mut c13: f64 = f64::NAN;
        let mut c14: f64 = f64::NAN;
        let mut c15: f64 = f64::NAN;
        let mut c16: f64 = f64::NAN;
        let mut c17: f64 = f64::NAN;
        let mut c18: f64 = f64::NAN;
        let mut c19: f64 = f64::NAN;
        let mut c1p: f64 = f64::NAN;
        let mut c2: f64 = f64::NAN;
        let mut c20: f64 = f64::NAN;
        let mut c21: f64 = f64::NAN;
        let mut c22: f64 = f64::NAN;
        let mut c23: f64 = f64::NAN;
        let mut c24: f64 = f64::NAN;
        let mut c25: f64 = f64::NAN;
        let mut c26: f64 = f64::NAN;
        let mut c27: f64 = f64::NAN;
        let mut c28: f64 = f64::NAN;
        let mut c29: f64 = f64::NAN;
        let mut c2p: f64 = f64::NAN;
        let mut c3: f64 = f64::NAN;
        let mut c30: f64 = f64::NAN;
        let mut c31: f64 = f64::NAN;
        let mut c32: f64 = f64::NAN;
        let mut c33: f64 = f64::NAN;
        let mut c34: f64 = f64::NAN;
        let mut c35: f64 = f64::NAN;
        let mut c36: f64 = f64::NAN;
        let mut c37: f64 = f64::NAN;
        let mut c38: f64 = f64::NAN;
        let mut c39: f64 = f64::NAN;
        let mut c3p: f64 = f64::NAN;
        let mut c4: f64 = f64::NAN;
        let mut c40: f64 = f64::NAN;
        let mut c41: f64 = f64::NAN;
        let mut c42: f64 = f64::NAN;
        let mut c43: f64 = f64::NAN;
        let mut c44: f64 = f64::NAN;
        let mut c45: f64 = f64::NAN;
        let mut c46: f64 = f64::NAN;
        let mut c47: f64 = f64::NAN;
        let mut c48: f64 = f64::NAN;
        let mut c49: f64 = f64::NAN;
        let mut c5: f64 = f64::NAN;
        let mut c50: f64 = f64::NAN;
        let mut c51: f64 = f64::NAN;
        let mut c52: f64 = f64::NAN;
        let mut c53: f64 = f64::NAN;
        let mut c54: f64 = f64::NAN;
        let mut c55: f64 = f64::NAN;
        let mut c56: f64 = f64::NAN;
        let mut c57: f64 = f64::NAN;
        let mut c58: f64 = f64::NAN;
        let mut c59: f64 = f64::NAN;
        let mut c6: f64 = f64::NAN;
        let mut c60: f64 = f64::NAN;
        let mut c61: f64 = f64::NAN;
        let mut c62: f64 = f64::NAN;
        let mut c63: f64 = f64::NAN;
        let mut c64: f64 = f64::NAN;
        let mut c65: f64 = f64::NAN;
        let mut c66: f64 = f64::NAN;
        let mut c67: f64 = f64::NAN;
        let mut c68: f64 = f64::NAN;
        let mut c69: f64 = f64::NAN;
        let mut c7: f64 = f64::NAN;
        let mut c70: f64 = f64::NAN;
        let mut c71: f64 = f64::NAN;
        let mut c72: f64 = f64::NAN;
        let mut c73: f64 = f64::NAN;
        let mut c74: f64 = f64::NAN;
        let mut c75: f64 = f64::NAN;
        let mut c76: f64 = f64::NAN;
        let mut c77: f64 = f64::NAN;
        let mut c78: f64 = f64::NAN;
        let mut c79: f64 = f64::NAN;
        let mut c8: f64 = f64::NAN;
        let mut c80: f64 = f64::NAN;
        let mut c9: f64 = f64::NAN;
        let mut ct: f64 = f64::NAN;
        let mut pnonx1: f64 = f64::NAN;
        let mut pnonx2: f64 = f64::NAN;
        let mut pnonx3: f64 = f64::NAN;
        let mut pnonx4: f64 = f64::NAN;
        let mut pnonx5: f64 = f64::NAN;
        let mut pnonx6: f64 = f64::NAN;
        let mut pnonx7: f64 = f64::NAN;
        let mut pnonx8: f64 = f64::NAN;
        let mut pnony1: f64 = f64::NAN;
        let mut pnony2: f64 = f64::NAN;
        let mut pnony3: f64 = f64::NAN;
        let mut pnony4: f64 = f64::NAN;
        let mut pnony5: f64 = f64::NAN;
        let mut pnony6: f64 = f64::NAN;
        let mut pnony7: f64 = f64::NAN;
        let mut pnony8: f64 = f64::NAN;
        let mut pnonz1: f64 = f64::NAN;
        let mut pnonz2: f64 = f64::NAN;
        let mut pnonz3: f64 = f64::NAN;
        let mut pnonz4: f64 = f64::NAN;
        let mut pnonz5: f64 = f64::NAN;
        let mut pnonz6: f64 = f64::NAN;
        let mut pnonz7: f64 = f64::NAN;
        let mut pnonz8: f64 = f64::NAN;
        let mut r: f64 = f64::NAN;
        let mut rho: f64 = f64::NAN;
        let mut rho2: f64 = f64::NAN;
        let mut s1: f64 = f64::NAN;
        let mut s1p: f64 = f64::NAN;
        let mut s2: f64 = f64::NAN;
        let mut s2p: f64 = f64::NAN;
        let mut s3: f64 = f64::NAN;
        let mut s3p: f64 = f64::NAN;
        let mut s4: f64 = f64::NAN;
        let mut s4p: f64 = f64::NAN;
        let mut s5: f64 = f64::NAN;
        let mut st: f64 = f64::NAN;
        let mut t1x: f64 = f64::NAN;
        let mut t1y: f64 = f64::NAN;
        let mut t1z: f64 = f64::NAN;
        let mut t2x: f64 = f64::NAN;
        let mut t2y: f64 = f64::NAN;
        let mut t2z: f64 = f64::NAN;
        let mut t3x: f64 = f64::NAN;
        let mut t3y: f64 = f64::NAN;
        let mut t3z: f64 = f64::NAN;
        let mut xks: f64 = f64::NAN;
        let unpack_1 = (
            (-19.0969),
            (-9.28828),
            (-0.129687),
            5.58594,
            22.5055,
            0.048375,
            0.0396953,
            0.0579023,
            (-13.675),
            (-6.70625),
            2.31875,
            11.4062,
            20.4562,
            0.047875,
            0.036375,
            0.05675,
            (-16.7125),
            (-16.4625),
            (-0.1625),
            5.1,
            23.7125,
            0.0355625,
            0.031875,
            0.053875,
        );
        pnonx1 = unpack_1.0;
        pnonx2 = unpack_1.1;
        pnonx3 = unpack_1.2;
        pnonx4 = unpack_1.3;
        pnonx5 = unpack_1.4;
        pnonx6 = unpack_1.5;
        pnonx7 = unpack_1.6;
        pnonx8 = unpack_1.7;
        pnony1 = unpack_1.8;
        pnony2 = unpack_1.9;
        pnony3 = unpack_1.10;
        pnony4 = unpack_1.11;
        pnony5 = unpack_1.12;
        pnony6 = unpack_1.13;
        pnony7 = unpack_1.14;
        pnony8 = unpack_1.15;
        pnonz1 = unpack_1.16;
        pnonz2 = unpack_1.17;
        pnonz3 = unpack_1.18;
        pnonz4 = unpack_1.19;
        pnonz5 = unpack_1.20;
        pnonz6 = unpack_1.21;
        pnonz7 = unpack_1.22;
        pnonz8 = unpack_1.23;
        let unpack_2 = (
            8.0719,
            (-7.39582),
            (-7.62341),
            0.684671,
            (-13.5672),
            11.6681,
            13.1154,
            (-0.890217),
            7.78726,
            (-5.38346),
            (-8.08738),
            0.609385,
            (-2.7041),
            3.53741,
            3.15549,
            (-1.11069),
            (-8.47555),
            0.278122,
            2.73514,
            4.55625,
            13.1134,
            1.15848,
            (-3.52648),
            (-8.24698),
            (-6.8571),
            (-2.81369),
            2.03795,
            4.64383,
            2.49309,
            (-1.22041),
            (-1.67432),
            (-0.422526),
            (-5.39796),
            7.10326,
            5.5373,
            (-13.1918),
            4.67853,
            (-7.60329),
            (-2.53066),
            7.76338,
            5.60165,
            5.34816,
            (-4.56441),
            7.05976,
            (-2.62723),
            (-0.529078),
            1.42019,
            (-2.93919),
            55.6338,
            (-1.55181),
            39.8311,
            (-80.6561),
            (-46.9655),
            32.8925,
            (-6.32296),
            19.7841,
            124.731,
            10.4347,
            (-30.7581),
            102.68,
            (-47.4037),
            (-3.31278),
            9.37141,
            (-50.0268),
            (-533.319),
            110.426,
            1000.2,
            (-1051.4),
            1619.48,
            589.855,
            (-1462.73),
            1087.1,
            (-1994.73),
            (-1654.12),
            1263.33,
            (-260.21),
            1424.84,
            1255.71,
            (-956.733),
            219.946,
        );
        a1 = unpack_2.0;
        a2 = unpack_2.1;
        a3 = unpack_2.2;
        a4 = unpack_2.3;
        a5 = unpack_2.4;
        a6 = unpack_2.5;
        a7 = unpack_2.6;
        a8 = unpack_2.7;
        a9 = unpack_2.8;
        a10 = unpack_2.9;
        a11 = unpack_2.10;
        a12 = unpack_2.11;
        a13 = unpack_2.12;
        a14 = unpack_2.13;
        a15 = unpack_2.14;
        a16 = unpack_2.15;
        a17 = unpack_2.16;
        a18 = unpack_2.17;
        a19 = unpack_2.18;
        a20 = unpack_2.19;
        a21 = unpack_2.20;
        a22 = unpack_2.21;
        a23 = unpack_2.22;
        a24 = unpack_2.23;
        a25 = unpack_2.24;
        a26 = unpack_2.25;
        a27 = unpack_2.26;
        a28 = unpack_2.27;
        a29 = unpack_2.28;
        a30 = unpack_2.29;
        a31 = unpack_2.30;
        a32 = unpack_2.31;
        a33 = unpack_2.32;
        a34 = unpack_2.33;
        a35 = unpack_2.34;
        a36 = unpack_2.35;
        a37 = unpack_2.36;
        a38 = unpack_2.37;
        a39 = unpack_2.38;
        a40 = unpack_2.39;
        a41 = unpack_2.40;
        a42 = unpack_2.41;
        a43 = unpack_2.42;
        a44 = unpack_2.43;
        a45 = unpack_2.44;
        a46 = unpack_2.45;
        a47 = unpack_2.46;
        a48 = unpack_2.47;
        a49 = unpack_2.48;
        a50 = unpack_2.49;
        a51 = unpack_2.50;
        a52 = unpack_2.51;
        a53 = unpack_2.52;
        a54 = unpack_2.53;
        a55 = unpack_2.54;
        a56 = unpack_2.55;
        a57 = unpack_2.56;
        a58 = unpack_2.57;
        a59 = unpack_2.58;
        a60 = unpack_2.59;
        a61 = unpack_2.60;
        a62 = unpack_2.61;
        a63 = unpack_2.62;
        a64 = unpack_2.63;
        a65 = unpack_2.64;
        a66 = unpack_2.65;
        a67 = unpack_2.66;
        a68 = unpack_2.67;
        a69 = unpack_2.68;
        a70 = unpack_2.69;
        a71 = unpack_2.70;
        a72 = unpack_2.71;
        a73 = unpack_2.72;
        a74 = unpack_2.73;
        a75 = unpack_2.74;
        a76 = unpack_2.75;
        a77 = unpack_2.76;
        a78 = unpack_2.77;
        a79 = unpack_2.78;
        a80 = unpack_2.79;
        let unpack_3 = (
            (-9.08427),
            10.6777,
            10.3288,
            (-0.969987),
            6.45257,
            (-8.42508),
            (-7.97464),
            1.41996,
            (-1.9249),
            3.93575,
            2.83283,
            (-1.48621),
            0.244033,
            (-0.757941),
            (-0.386557),
            0.344566,
            9.56674,
            (-2.5365),
            (-3.32916),
            (-5.86712),
            (-6.19625),
            1.83879,
            2.52772,
            4.34417,
            1.87268,
            (-2.13213),
            (-1.69134),
            (-0.176379),
            (-0.261359),
            0.566419,
            0.3138,
            (-0.134699),
            (-3.83086),
            (-8.4154),
            4.77005,
            (-9.31479),
            37.5715,
            19.3992,
            (-17.9582),
            36.4604,
            (-14.9993),
            (-3.1442),
            6.17409,
            (-15.5519),
            2.28621,
            (-0.00891549),
            (-0.462912),
            2.47314,
            41.7555,
            208.614,
            (-45.7861),
            (-77.8687),
            239.357,
            (-67.9226),
            66.8743,
            238.534,
            (-112.136),
            16.2069,
            (-40.4706),
            (-134.328),
            21.56,
            (-0.201725),
            2.21,
            32.5855,
            (-108.217),
            (-1005.98),
            585.753,
            323.668,
            (-817.056),
            235.75,
            (-560.965),
            (-576.892),
            684.193,
            85.0275,
            168.394,
            477.776,
            (-289.253),
            (-123.216),
            75.6501,
            (-178.605),
        );
        b1 = unpack_3.0;
        b2 = unpack_3.1;
        b3 = unpack_3.2;
        b4 = unpack_3.3;
        b5 = unpack_3.4;
        b6 = unpack_3.5;
        b7 = unpack_3.6;
        b8 = unpack_3.7;
        b9 = unpack_3.8;
        b10 = unpack_3.9;
        b11 = unpack_3.10;
        b12 = unpack_3.11;
        b13 = unpack_3.12;
        b14 = unpack_3.13;
        b15 = unpack_3.14;
        b16 = unpack_3.15;
        b17 = unpack_3.16;
        b18 = unpack_3.17;
        b19 = unpack_3.18;
        b20 = unpack_3.19;
        b21 = unpack_3.20;
        b22 = unpack_3.21;
        b23 = unpack_3.22;
        b24 = unpack_3.23;
        b25 = unpack_3.24;
        b26 = unpack_3.25;
        b27 = unpack_3.26;
        b28 = unpack_3.27;
        b29 = unpack_3.28;
        b30 = unpack_3.29;
        b31 = unpack_3.30;
        b32 = unpack_3.31;
        b33 = unpack_3.32;
        b34 = unpack_3.33;
        b35 = unpack_3.34;
        b36 = unpack_3.35;
        b37 = unpack_3.36;
        b38 = unpack_3.37;
        b39 = unpack_3.38;
        b40 = unpack_3.39;
        b41 = unpack_3.40;
        b42 = unpack_3.41;
        b43 = unpack_3.42;
        b44 = unpack_3.43;
        b45 = unpack_3.44;
        b46 = unpack_3.45;
        b47 = unpack_3.46;
        b48 = unpack_3.47;
        b49 = unpack_3.48;
        b50 = unpack_3.49;
        b51 = unpack_3.50;
        b52 = unpack_3.51;
        b53 = unpack_3.52;
        b54 = unpack_3.53;
        b55 = unpack_3.54;
        b56 = unpack_3.55;
        b57 = unpack_3.56;
        b58 = unpack_3.57;
        b59 = unpack_3.58;
        b60 = unpack_3.59;
        b61 = unpack_3.60;
        b62 = unpack_3.61;
        b63 = unpack_3.62;
        b64 = unpack_3.63;
        b65 = unpack_3.64;
        b66 = unpack_3.65;
        b67 = unpack_3.66;
        b68 = unpack_3.67;
        b69 = unpack_3.68;
        b70 = unpack_3.69;
        b71 = unpack_3.70;
        b72 = unpack_3.71;
        b73 = unpack_3.72;
        b74 = unpack_3.73;
        b75 = unpack_3.74;
        b76 = unpack_3.75;
        b77 = unpack_3.76;
        b78 = unpack_3.77;
        b79 = unpack_3.78;
        b80 = unpack_3.79;
        let unpack_4 = (
            1167.61,
            (-917.782),
            (-1253.2),
            (-274.128),
            (-1538.75),
            1257.62,
            1745.07,
            113.479,
            393.326,
            (-426.858),
            (-641.1),
            190.833,
            (-29.9435),
            (-1.04881),
            117.125,
            (-25.7663),
            (-1168.16),
            910.247,
            1239.31,
            289.515,
            1540.56,
            (-1248.29),
            (-1727.61),
            (-131.785),
            (-394.577),
            426.163,
            637.422,
            (-187.965),
            30.0348,
            0.221898,
            (-116.68),
            26.0291,
            12.6804,
            4.84091,
            1.18166,
            (-2.75946),
            (-17.9822),
            (-6.80357),
            (-1.47134),
            3.02266,
            4.79648,
            0.665255,
            (-0.256229),
            (-0.0857282),
            (-0.588997),
            0.0634812,
            0.164303,
            (-0.15285),
            22.2524,
            (-22.4376),
            (-3.85595),
            6.07625,
            (-105.959),
            (-41.6698),
            0.378615,
            1.55958,
            44.3981,
            18.8521,
            3.19466,
            5.89142,
            (-8.63227),
            (-2.36418),
            (-1.027),
            (-2.31515),
            1035.38,
            2040.66,
            (-131.881),
            (-744.533),
            (-3274.93),
            (-4845.61),
            482.438,
            1567.43,
            1354.02,
            2040.47,
            (-151.653),
            (-845.012),
            (-111.723),
            (-265.343),
            (-26.1171),
            216.632,
        );
        c1 = unpack_4.0;
        c2 = unpack_4.1;
        c3 = unpack_4.2;
        c4 = unpack_4.3;
        c5 = unpack_4.4;
        c6 = unpack_4.5;
        c7 = unpack_4.6;
        c8 = unpack_4.7;
        c9 = unpack_4.8;
        c10 = unpack_4.9;
        c11 = unpack_4.10;
        c12 = unpack_4.11;
        c13 = unpack_4.12;
        c14 = unpack_4.13;
        c15 = unpack_4.14;
        c16 = unpack_4.15;
        c17 = unpack_4.16;
        c18 = unpack_4.17;
        c19 = unpack_4.18;
        c20 = unpack_4.19;
        c21 = unpack_4.20;
        c22 = unpack_4.21;
        c23 = unpack_4.22;
        c24 = unpack_4.23;
        c25 = unpack_4.24;
        c26 = unpack_4.25;
        c27 = unpack_4.26;
        c28 = unpack_4.27;
        c29 = unpack_4.28;
        c30 = unpack_4.29;
        c31 = unpack_4.30;
        c32 = unpack_4.31;
        c33 = unpack_4.32;
        c34 = unpack_4.33;
        c35 = unpack_4.34;
        c36 = unpack_4.35;
        c37 = unpack_4.36;
        c38 = unpack_4.37;
        c39 = unpack_4.38;
        c40 = unpack_4.39;
        c41 = unpack_4.40;
        c42 = unpack_4.41;
        c43 = unpack_4.42;
        c44 = unpack_4.43;
        c45 = unpack_4.44;
        c46 = unpack_4.45;
        c47 = unpack_4.46;
        c48 = unpack_4.47;
        c49 = unpack_4.48;
        c50 = unpack_4.49;
        c51 = unpack_4.50;
        c52 = unpack_4.51;
        c53 = unpack_4.52;
        c54 = unpack_4.53;
        c55 = unpack_4.54;
        c56 = unpack_4.55;
        c57 = unpack_4.56;
        c58 = unpack_4.57;
        c59 = unpack_4.58;
        c60 = unpack_4.59;
        c61 = unpack_4.60;
        c62 = unpack_4.61;
        c63 = unpack_4.62;
        c64 = unpack_4.63;
        c65 = unpack_4.64;
        c66 = unpack_4.65;
        c67 = unpack_4.66;
        c68 = unpack_4.67;
        c69 = unpack_4.68;
        c70 = unpack_4.69;
        c71 = unpack_4.70;
        c72 = unpack_4.71;
        c73 = unpack_4.72;
        c74 = unpack_4.73;
        c75 = unpack_4.74;
        c76 = unpack_4.75;
        c77 = unpack_4.76;
        c78 = unpack_4.77;
        c79 = unpack_4.78;
        c80 = unpack_4.79;
        xks = self.xksi(x, y, z);
        t1x = (xks / ((xks).powf(2.0) + (pnonx6).powf(2.0)).sqrt());
        t2x = ((pnonx7).powf(3.0) / (((xks).powf(2.0) + (pnonx7).powf(2.0)).sqrt()).powf(3.0));
        t3x = (((xks / (((xks).powf(2.0) + (pnonx8).powf(2.0)).sqrt()).powf(5.0)) * 3.493856)
            * (pnonx8).powf(4.0));
        t1y = (xks / ((xks).powf(2.0) + (pnony6).powf(2.0)).sqrt());
        t2y = ((pnony7).powf(3.0) / (((xks).powf(2.0) + (pnony7).powf(2.0)).sqrt()).powf(3.0));
        t3y = (((xks / (((xks).powf(2.0) + (pnony8).powf(2.0)).sqrt()).powf(5.0)) * 3.493856)
            * (pnony8).powf(4.0));
        t1z = (xks / ((xks).powf(2.0) + (pnonz6).powf(2.0)).sqrt());
        t2z = ((pnonz7).powf(3.0) / (((xks).powf(2.0) + (pnonz7).powf(2.0)).sqrt()).powf(3.0));
        t3z = (((xks / (((xks).powf(2.0) + (pnonz8).powf(2.0)).sqrt()).powf(5.0)) * 3.493856)
            * (pnonz8).powf(4.0));
        rho2 = ((x * x) + (y * y));
        r = (rho2 + (z * z)).sqrt();
        rho = (rho2).sqrt();
        c1p = (x / rho);
        s1p = (y / rho);
        s2p = ((2.0 * s1p) * c1p);
        c2p = ((c1p * c1p) - (s1p * s1p));
        s3p = ((s2p * c1p) + (c2p * s1p));
        c3p = ((c2p * c1p) - (s2p * s1p));
        s4p = ((s3p * c1p) + (c3p * s1p));
        ct = (z / r);
        st = (rho / r);
        s1 = self.fexp(ct, pnonx1);
        s2 = self.fexp(ct, pnonx2);
        s3 = self.fexp(ct, pnonx3);
        s4 = self.fexp(ct, pnonx4);
        s5 = self.fexp(ct, pnonx5);
        bx = (((((s1
            * ((((((a1 + (a2 * t1x)) + (a3 * t2x)) + (a4 * t3x))
                + (c1p * (((a5 + (a6 * t1x)) + (a7 * t2x)) + (a8 * t3x))))
                + (c2p * (((a9 + (a10 * t1x)) + (a11 * t2x)) + (a12 * t3x))))
                + (c3p * (((a13 + (a14 * t1x)) + (a15 * t2x)) + (a16 * t3x)))))
            + (s2
                * ((((((a17 + (a18 * t1x)) + (a19 * t2x)) + (a20 * t3x))
                    + (c1p * (((a21 + (a22 * t1x)) + (a23 * t2x)) + (a24 * t3x))))
                    + (c2p * (((a25 + (a26 * t1x)) + (a27 * t2x)) + (a28 * t3x))))
                    + (c3p * (((a29 + (a30 * t1x)) + (a31 * t2x)) + (a32 * t3x))))))
            + (s3
                * ((((((a33 + (a34 * t1x)) + (a35 * t2x)) + (a36 * t3x))
                    + (c1p * (((a37 + (a38 * t1x)) + (a39 * t2x)) + (a40 * t3x))))
                    + (c2p * (((a41 + (a42 * t1x)) + (a43 * t2x)) + (a44 * t3x))))
                    + (c3p * (((a45 + (a46 * t1x)) + (a47 * t2x)) + (a48 * t3x))))))
            + (s4
                * ((((((a49 + (a50 * t1x)) + (a51 * t2x)) + (a52 * t3x))
                    + (c1p * (((a53 + (a54 * t1x)) + (a55 * t2x)) + (a56 * t3x))))
                    + (c2p * (((a57 + (a58 * t1x)) + (a59 * t2x)) + (a60 * t3x))))
                    + (c3p * (((a61 + (a62 * t1x)) + (a63 * t2x)) + (a64 * t3x))))))
            + (s5
                * ((((((a65 + (a66 * t1x)) + (a67 * t2x)) + (a68 * t3x))
                    + (c1p * (((a69 + (a70 * t1x)) + (a71 * t2x)) + (a72 * t3x))))
                    + (c2p * (((a73 + (a74 * t1x)) + (a75 * t2x)) + (a76 * t3x))))
                    + (c3p * (((a77 + (a78 * t1x)) + (a79 * t2x)) + (a80 * t3x))))));
        s1 = self.fexp(ct, pnony1);
        s2 = self.fexp(ct, pnony2);
        s3 = self.fexp(ct, pnony3);
        s4 = self.fexp(ct, pnony4);
        s5 = self.fexp(ct, pnony5);
        by = (((((s1
            * ((((s1p * (((b1 + (b2 * t1y)) + (b3 * t2y)) + (b4 * t3y)))
                + (s2p * (((b5 + (b6 * t1y)) + (b7 * t2y)) + (b8 * t3y))))
                + (s3p * (((b9 + (b10 * t1y)) + (b11 * t2y)) + (b12 * t3y))))
                + (s4p * (((b13 + (b14 * t1y)) + (b15 * t2y)) + (b16 * t3y)))))
            + (s2
                * ((((s1p * (((b17 + (b18 * t1y)) + (b19 * t2y)) + (b20 * t3y)))
                    + (s2p * (((b21 + (b22 * t1y)) + (b23 * t2y)) + (b24 * t3y))))
                    + (s3p * (((b25 + (b26 * t1y)) + (b27 * t2y)) + (b28 * t3y))))
                    + (s4p * (((b29 + (b30 * t1y)) + (b31 * t2y)) + (b32 * t3y))))))
            + (s3
                * ((((s1p * (((b33 + (b34 * t1y)) + (b35 * t2y)) + (b36 * t3y)))
                    + (s2p * (((b37 + (b38 * t1y)) + (b39 * t2y)) + (b40 * t3y))))
                    + (s3p * (((b41 + (b42 * t1y)) + (b43 * t2y)) + (b44 * t3y))))
                    + (s4p * (((b45 + (b46 * t1y)) + (b47 * t2y)) + (b48 * t3y))))))
            + (s4
                * ((((s1p * (((b49 + (b50 * t1y)) + (b51 * t2y)) + (b52 * t3y)))
                    + (s2p * (((b53 + (b54 * t1y)) + (b55 * t2y)) + (b56 * t3y))))
                    + (s3p * (((b57 + (b58 * t1y)) + (b59 * t2y)) + (b60 * t3y))))
                    + (s4p * (((b61 + (b62 * t1y)) + (b63 * t2y)) + (b64 * t3y))))))
            + (s5
                * ((((s1p * (((b65 + (b66 * t1y)) + (b67 * t2y)) + (b68 * t3y)))
                    + (s2p * (((b69 + (b70 * t1y)) + (b71 * t2y)) + (b72 * t3y))))
                    + (s3p * (((b73 + (b74 * t1y)) + (b75 * t2y)) + (b76 * t3y))))
                    + (s4p * (((b77 + (b78 * t1y)) + (b79 * t2y)) + (b80 * t3y))))));
        s1 = self.fexp1(ct, pnonz1);
        s2 = self.fexp1(ct, pnonz2);
        s3 = self.fexp1(ct, pnonz3);
        s4 = self.fexp1(ct, pnonz4);
        s5 = self.fexp1(ct, pnonz5);
        bz = (((((s1
            * ((((((c1 + (c2 * t1z)) + (c3 * t2z)) + (c4 * t3z))
                + (c1p * (((c5 + (c6 * t1z)) + (c7 * t2z)) + (c8 * t3z))))
                + (c2p * (((c9 + (c10 * t1z)) + (c11 * t2z)) + (c12 * t3z))))
                + (c3p * (((c13 + (c14 * t1z)) + (c15 * t2z)) + (c16 * t3z)))))
            + (s2
                * ((((((c17 + (c18 * t1z)) + (c19 * t2z)) + (c20 * t3z))
                    + (c1p * (((c21 + (c22 * t1z)) + (c23 * t2z)) + (c24 * t3z))))
                    + (c2p * (((c25 + (c26 * t1z)) + (c27 * t2z)) + (c28 * t3z))))
                    + (c3p * (((c29 + (c30 * t1z)) + (c31 * t2z)) + (c32 * t3z))))))
            + (s3
                * ((((((c33 + (c34 * t1z)) + (c35 * t2z)) + (c36 * t3z))
                    + (c1p * (((c37 + (c38 * t1z)) + (c39 * t2z)) + (c40 * t3z))))
                    + (c2p * (((c41 + (c42 * t1z)) + (c43 * t2z)) + (c44 * t3z))))
                    + (c3p * (((c45 + (c46 * t1z)) + (c47 * t2z)) + (c48 * t3z))))))
            + (s4
                * ((((((c49 + (c50 * t1z)) + (c51 * t2z)) + (c52 * t3z))
                    + (c1p * (((c53 + (c54 * t1z)) + (c55 * t2z)) + (c56 * t3z))))
                    + (c2p * (((c57 + (c58 * t1z)) + (c59 * t2z)) + (c60 * t3z))))
                    + (c3p * (((c61 + (c62 * t1z)) + (c63 * t2z)) + (c64 * t3z))))))
            + (s5
                * ((((((c65 + (c66 * t1z)) + (c67 * t2z)) + (c68 * t3z))
                    + (c1p * (((c69 + (c70 * t1z)) + (c71 * t2z)) + (c72 * t3z))))
                    + (c2p * (((c73 + (c74 * t1z)) + (c75 * t2z)) + (c76 * t3z))))
                    + (c3p * (((c77 + (c78 * t1z)) + (c79 * t2z)) + (c80 * t3z))))));
        return (bx, by, bz);
    }

    fn r2inner(&mut self, mut x: f64, mut y: f64, mut z: f64) -> (f64, f64, f64) {
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut cbx: [f64; 5] = [f64::NAN; 5];
        let mut cby: [f64; 5] = [f64::NAN; 5];
        let mut cbz: [f64; 5] = [f64::NAN; 5];
        let mut dbx6: f64 = f64::NAN;
        let mut dbx7: f64 = f64::NAN;
        let mut dbx8: f64 = f64::NAN;
        let mut dby6: f64 = f64::NAN;
        let mut dby7: f64 = f64::NAN;
        let mut dby8: f64 = f64::NAN;
        let mut dbz6: f64 = f64::NAN;
        let mut dbz7: f64 = f64::NAN;
        let mut dbz8: f64 = f64::NAN;
        let mut pl1: f64 = f64::NAN;
        let mut pl2: f64 = f64::NAN;
        let mut pl3: f64 = f64::NAN;
        let mut pl4: f64 = f64::NAN;
        let mut pl5: f64 = f64::NAN;
        let mut pl6: f64 = f64::NAN;
        let mut pl7: f64 = f64::NAN;
        let mut pl8: f64 = f64::NAN;
        let mut pn1: f64 = f64::NAN;
        let mut pn2: f64 = f64::NAN;
        let mut pn3: f64 = f64::NAN;
        let mut pn4: f64 = f64::NAN;
        let mut pn5: f64 = f64::NAN;
        let mut pn6: f64 = f64::NAN;
        let mut pn7: f64 = f64::NAN;
        let mut pn8: f64 = f64::NAN;
        let unpack_1 = (
            154.185,
            (-2.12446),
            0.0601735,
            (-0.00153954),
            3.55077e-05,
            29.9996,
            262.886,
            99.9132,
        );
        pl1 = unpack_1.0;
        pl2 = unpack_1.1;
        pl3 = unpack_1.2;
        pl4 = unpack_1.3;
        pl5 = unpack_1.4;
        pl6 = unpack_1.5;
        pl7 = unpack_1.6;
        pl8 = unpack_1.7;
        let unpack_2 = (
            (-8.1902),
            6.5239,
            5.504,
            7.7815,
            0.8573,
            3.0986,
            0.0774,
            (-0.038),
        );
        pn1 = unpack_2.0;
        pn2 = unpack_2.1;
        pn3 = unpack_2.2;
        pn4 = unpack_2.3;
        pn5 = unpack_2.4;
        pn6 = unpack_2.5;
        pn7 = unpack_2.6;
        pn8 = unpack_2.7;
        let unpack_3 = self.bconic(x, y, z, 5.0);
        cbx = unpack_3.0;
        cby = unpack_3.1;
        cbz = unpack_3.2;
        let unpack_4 = self.loops4(x, y, z, pn1, pn2, pn3, pn4, pn5, pn6);
        dbx8 = unpack_4.0;
        dby8 = unpack_4.1;
        dbz8 = unpack_4.2;
        let unpack_5 = self.dipdistr((x - pn7), y, z, 0.0);
        dbx6 = unpack_5.0;
        dby6 = unpack_5.1;
        dbz6 = unpack_5.2;
        let unpack_6 = self.dipdistr((x - pn8), y, z, 1.0);
        dbx7 = unpack_6.0;
        dby7 = unpack_6.1;
        dbz7 = unpack_6.2;
        bx = ((((((((pl1 * cbx[(0.0) as usize]) + (pl2 * cbx[(1.0) as usize]))
            + (pl3 * cbx[(2.0) as usize]))
            + (pl4 * cbx[(3.0) as usize]))
            + (pl5 * cbx[(4.0) as usize]))
            + (pl6 * dbx6))
            + (pl7 * dbx7))
            + (pl8 * dbx8));
        by = ((((((((pl1 * cby[(0.0) as usize]) + (pl2 * cby[(1.0) as usize]))
            + (pl3 * cby[(2.0) as usize]))
            + (pl4 * cby[(3.0) as usize]))
            + (pl5 * cby[(4.0) as usize]))
            + (pl6 * dby6))
            + (pl7 * dby7))
            + (pl8 * dby8));
        bz = ((((((((pl1 * cbz[(0.0) as usize]) + (pl2 * cbz[(1.0) as usize]))
            + (pl3 * cbz[(2.0) as usize]))
            + (pl4 * cbz[(3.0) as usize]))
            + (pl5 * cbz[(4.0) as usize]))
            + (pl6 * dbz6))
            + (pl7 * dbz7))
            + (pl8 * dbz8));
        return (bx, by, bz);
    }

    fn bconic(
        &mut self,
        mut x: f64,
        mut y: f64,
        mut z: f64,
        mut nmax: f64,
    ) -> ([f64; 5], [f64; 5], [f64; 5]) {
        let mut bf: f64 = f64::NAN;
        let mut bt: f64 = f64::NAN;
        let mut c: f64 = f64::NAN;
        let mut cbx: [f64; 5] = [f64::NAN; 5];
        let mut cby: [f64; 5] = [f64::NAN; 5];
        let mut cbz: [f64; 5] = [f64::NAN; 5];
        let mut cf: f64 = f64::NAN;
        let mut cfm: f64 = f64::NAN;
        let mut cfm1: f64 = f64::NAN;
        let mut ch: f64 = f64::NAN;
        let mut cnh: f64 = f64::NAN;
        let mut cnhm: f64 = f64::NAN;
        let mut cnhm1: f64 = f64::NAN;
        let mut m: f64 = f64::NAN;
        let mut m1: f64 = f64::NAN;
        let mut r: f64 = f64::NAN;
        let mut r2: f64 = f64::NAN;
        let mut ro: f64 = f64::NAN;
        let mut ro2: f64 = f64::NAN;
        let mut s: f64 = f64::NAN;
        let mut sf: f64 = f64::NAN;
        let mut sfm: f64 = f64::NAN;
        let mut sfm1: f64 = f64::NAN;
        let mut sh: f64 = f64::NAN;
        let mut tnh: f64 = f64::NAN;
        let mut tnhm: f64 = f64::NAN;
        let mut tnhm1: f64 = f64::NAN;
        cbx = [f64::NAN; 5];
        cby = [f64::NAN; 5];
        cbz = [f64::NAN; 5];
        ro2 = ((x).powf(2.0) + (y).powf(2.0));
        ro = (ro2).sqrt();
        cf = (x / ro);
        sf = (y / ro);
        cfm1 = 1.0;
        sfm1 = 0.0;
        r2 = (ro2 + (z).powf(2.0));
        r = (r2).sqrt();
        c = (z / r);
        s = (ro / r);
        ch = (0.5 * (1.0 + c)).sqrt();
        sh = (0.5 * (1.0 - c)).sqrt();
        tnhm1 = 1.0;
        cnhm1 = 1.0;
        tnh = (sh / ch);
        cnh = (1.0 / tnh);
        for m_index in 0..(nmax) as usize {
            m = m_index as f64;
            m1 = (m + 1.0);
            cfm = ((cfm1 * cf) - (sfm1 * sf));
            sfm = ((cfm1 * sf) + (sfm1 * cf));
            cfm1 = cfm;
            sfm1 = sfm;
            tnhm = (tnhm1 * tnh);
            cnhm = (cnhm1 * cnh);
            bt = (((m1 * cfm) / (r * s)) * (tnhm + cnhm));
            bf = (((((-0.5) * m1) * sfm) / r)
                * ((tnhm1 / (ch).powf(2.0)) - (cnhm1 / (sh).powf(2.0))));
            tnhm1 = tnhm;
            cnhm1 = cnhm;
            cbx[(m) as usize] = (((bt * c) * cf) - (bf * sf));
            cby[(m) as usize] = (((bt * c) * sf) + (bf * cf));
            cbz[(m) as usize] = ((-bt) * s);
        }
        return (cbx, cby, cbz);
    }

    fn dipdistr(&mut self, mut x: f64, mut y: f64, mut z: f64, mut mode: f64) -> (f64, f64, f64) {
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut r2: f64 = f64::NAN;
        let mut r3: f64 = f64::NAN;
        let mut rho2: f64 = f64::NAN;
        let mut x2: f64 = f64::NAN;
        x2 = (x * x);
        rho2 = (x2 + (y * y));
        r2 = (rho2 + (z * z));
        r3 = (r2 * (r2).sqrt());
        if (mode == 0.0) {
            bx = (((z / (rho2).powf(2.0)) * ((r2 * ((y * y) - x2)) - (rho2 * x2))) / r3);
            by = ((((((-x) * y) * z) / (rho2).powf(2.0)) * ((2.0 * r2) + rho2)) / r3);
            bz = (x / r3);
        } else {
            bx = ((z / (rho2).powf(2.0)) * ((y * y) - x2));
            by = (((((-2.0) * x) * y) * z) / (rho2).powf(2.0));
            bz = (x / rho2);
        }
        return (bx, by, bz);
    }

    fn intercon(&mut self, mut x: f64, mut y: f64, mut z: f64) -> (f64, f64, f64) {
        let mut a: [f64; 15] = [f64::NAN; 15];
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut cypi: f64 = f64::NAN;
        let mut czrk: f64 = f64::NAN;
        let mut epr: f64 = f64::NAN;
        let mut hx: f64 = f64::NAN;
        let mut hy: f64 = f64::NAN;
        let mut hz: f64 = f64::NAN;
        let mut i: f64 = f64::NAN;
        let mut k: f64 = f64::NAN;
        let mut l: f64 = f64::NAN;
        let mut p: [f64; 3] = [f64::NAN; 3];
        let mut r: [f64; 3] = [f64::NAN; 3];
        let mut rp: [f64; 3] = [f64::NAN; 3];
        let mut rr: [f64; 3] = [f64::NAN; 3];
        let mut sqpr: f64 = f64::NAN;
        let mut sypi: f64 = f64::NAN;
        let mut szrk: f64 = f64::NAN;
        a = [
            (-8.411078731),
            5932254.951,
            (-9073284.93),
            (-11.68794634),
            6027598.824,
            (-9218378.368),
            (-6.508798398),
            (-11824.42793),
            18015.66212,
            7.99754043,
            13.9669886,
            90.24475036,
            16.75728834,
            1015.645781,
            1553.493216,
        ];
        p = [a[9], a[10], a[11]];
        r = [a[12], a[13], a[14]];
        rp = [(1.0 / p[0]), (1.0 / p[1]), (1.0 / p[2])];
        rr = [(1.0 / r[0]), (1.0 / r[1]), (1.0 / r[2])];
        l = 0.0;
        let unpack_1 = [0.0; 3];
        bx = unpack_1[0];
        by = unpack_1[1];
        bz = unpack_1[2];
        for i_index in 0..(3.0) as usize {
            i = i_index as f64;
            cypi = (y * rp[(i) as usize]).cos();
            sypi = (y * rp[(i) as usize]).sin();
            for k_index in 0..(3.0) as usize {
                k = k_index as f64;
                szrk = (z * rr[(k) as usize]).sin();
                czrk = (z * rr[(k) as usize]).cos();
                sqpr = ((rp[(i) as usize]).powf(2.0) + (rr[(k) as usize]).powf(2.0)).sqrt();
                epr = (x * sqpr).exp();
                hx = ((((-sqpr) * epr) * cypi) * szrk);
                hy = (((rp[(i) as usize] * epr) * sypi) * szrk);
                hz = ((((-rr[(k) as usize]) * epr) * cypi) * czrk);
                bx = (bx + (a[(l) as usize] * hx));
                by = (by + (a[(l) as usize] * hy));
                bz = (bz + (a[(l) as usize] * hz));
                l += 1.0;
            }
        }
        return (bx, by, bz);
    }

    fn dipole(&mut self, mut ps: f64, mut x: f64, mut y: f64, mut z: f64) -> (f64, f64, f64) {
        let mut bx: f64 = f64::NAN;
        let mut by: f64 = f64::NAN;
        let mut bz: f64 = f64::NAN;
        let mut cps: f64 = f64::NAN;
        let mut p: f64 = f64::NAN;
        let mut q: f64 = f64::NAN;
        let mut sps: f64 = f64::NAN;
        let mut t: f64 = f64::NAN;
        let mut u: f64 = f64::NAN;
        let mut v: f64 = f64::NAN;
        sps = (ps).sin();
        cps = (ps).cos();
        p = (x).powf(2.0);
        u = (z).powf(2.0);
        v = ((3.0 * z) * x);
        t = (y).powf(2.0);
        q = (30574.0 / (((p + t) + u).sqrt()).powf(5.0));
        bx = (q * ((((t + u) - (2.0 * p)) * sps) - (v * cps)));
        by = ((((-3.0) * y) * q) * ((x * sps) + (z * cps)));
        bz = (q * ((((p + t) - (2.0 * u)) * cps) - (v * sps)));
        return (bx, by, bz);
    }
}
