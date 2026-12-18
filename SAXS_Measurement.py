"""
"""

from scipy import optimize
import numpy as np
import re
from os.path import join
from matplotlib.colors import LogNorm
from pylab import cm
import matplotlib.pyplot as plt
import pandas as pd
import subprocess
import datetime as dt
from typing import ClassVar

import shutil
import os
import tempfile
from importlib.resources import files
from pathlib import Path

import sasmodels
from sasmodels import data as sasmodels_data
# import importlib

# def _require(module: str, extra: str = "detector"):
#     try:
#         return importlib.import_module(module)
#     except ImportError as e:
#         raise ImportError(
#             f"'{module}' is needed for this feature: pip install jolymer[{extra}]"
#         ) from e

# # in the detector subclass
# def get_sasImage(self, filename=None, frame=None):
#     fabio = _require("fabio")
#     path = Path(filename) if filename else self.get_filename_sasImage()
#     if not path.is_file():
#         raise FileNotFoundError(f"Detector image not found: {path}")
#     try:
#         return fabio.open(path, frame=frame).data
#     except Exception as e:
#         raise OSError(f"Could not read frame {frame} of {path}") from e
import pyFAI
import fabio

from .. import database_operations as dbo
from ..Measurement import Measurement
from .. import os_utility as osu

from dataclasses import dataclass

def _colorbar(mappable):
    from mpl_toolkits.axes_grid1 import make_axes_locatable
    import matplotlib.pyplot as plt
    last_axes = plt.gca()
    ax = mappable.axes
    fig = ax.figure
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="5%", pad=0.05)
    cbar = fig.colorbar(mappable, cax=cax)
    plt.sca(last_axes)
    return cbar

@dataclass(eq=False)
class SAXS_Measurement(Measurement):

    instrument: ClassVar[str] = "no instrument"

    rawpath: str= ''
    path: str = '~'
    filename: str='merge_001.dat'
    name: str='unnamed'
    short_name: str='unnamed'
    angular_unit: str='A' # or 'nm'
    gromacs_path: str='not defined'
    qmax: float=np.inf
    qmin: float=0
    color: str=None
    marker: str=None
    linestyle: str=''
    shift: float=1

    imagepath: str=''
    waxs_imagepath: str=''

    data_df: pd.DataFrame=None
    seqi: int=0
    time: float=0.0
    datetime: dt.datetime | None = None

    def __post_init__(self):
        if self.angular_unit=='A':
            self.str_angular_unit ='$\\mathrm{\\AA^{-1}}$'
        if self.angular_unit=='nm':
            self.str_angular_unit ='$\\mathrm{nm^{-1}}$'

    def get_filename(self):
        return join(self.path, self.filename)

    _Q_TO_NM = {"nm": 1.0, "A": 10.0}

    def _q_factor(self, src: str, dst: str) -> float:
        """Multiply q given in `src` by this to get q in `dst`."""
        return self._Q_TO_NM[src] / self._Q_TO_NM[dst]

    def get_data(self, engine="pandas", reload=False, angular_unit=None,
                 qmin=0.0, qmax=np.inf, scale=1.0, path=None, **load_kwargs):
        if engine not in {"pandas", "sasview"}:
            raise ValueError(f"engine {engine!r} not implemented!")
        if engine == "sasview":
            return self.load_data_without_nan_rows(path or self.get_filename(), **load_kwargs)
        if self.data_df is None or reload or path is not None:
            raw = self.load_data_without_nan_rows(path or self.get_filename(), **load_kwargs)
            df = pd.DataFrame({"q": raw.x, "I": raw.y, "err_I": raw.dy})
            df = df.replace([np.inf, -np.inf], np.nan).dropna()   # NaN rows ignored
            if path is None:                                      # only cache the default file
                self.data_df = df
        else:
            df = self.data_df
        unit = angular_unit or self.angular_unit
        f = self._q_factor(self.angular_unit, unit)
        lo = max(self.qmin, qmin / f)          # filter in native units
        hi = min(self.qmax, qmax / f)
        out = df[(df.q > lo) & (df.q < hi)].copy()
        out["q"] *= f
        out[["I", "err_I"]] *= scale
        return out

    def save_data(self, filepath, df=None, **kwargs):
        if df is None:
            df = self.get_data(engine='pandas', **kwargs)
        df.to_csv(filepath, sep='\t', float_format='{:.7e}'.format, index=False)

    def get_filename_sasImage(self):
        with open(self.get_filename(), 'r') as f:
            lines = f.readlines()
        matched_lines = [line for line in lines if re.search('Sample filename', line)]
        filename = matched_lines[0].split()[0]
        return join(self.rawpath, filename)
        return self.imagepath

    def get_sasImage(self, filename=None, data=True, frame=None):
        if filename is None:
            if data:
                print('test', self.get_filename_sasImage())
                return fabio.open(self.get_filename_sasImage(), frame=frame).data
            else:
                return fabio.open(self.get_filename_sasImage(frame=frame))
        else:
            if data:
                return fabio.open(filename, frame=frame).data
            else:
                return fabio.open(filename, frame=frame)

    def pyfai_integrate1d(self, mask=None):
        masked_image = self.get_masked()
        nbins=200.
        sdd = self.sasImage.detector_distance[0]
        centerx, centery = masked_image.center
        pixelsizex, pixelsizey = masked_image.pixel_size
        ai = pyFAI.azimuthalIntegrator.AzimuthalIntegrator(dist=sdd,
                                                           poni1=centerx*pixelsizex,
                                                           poni2=centery*pixelsizey,
                                                           detector='pilatus300k')
        # ai.setFit2D(sdd, centerx, centery)
        ai.wavelength = masked_image.wavelength[0] * 10**-10
        q, I, err_I = ai.integrate1d(data=masked_image.data, npt=nbins,
                                     unit="q_nm^-1", mask=masked_image.mask,
                                     error_model='poisson', correctSolidAngle=True)
        dict={'q':q, 'I':I/self.exposure_time, 'err_I':err_I/self.exposure_time}
        df = pd.DataFrame(dict)
        return df

    def show_sasImage(
        self,
        filename=None,
        ax=None,
        vmin=1,
        vmax=1000,
        frame=None,
        mask=None,
        mask_above=10000,
        reject_outliers=False,
        outlier_sigma=8,
        **kwargs,
    ):
        if ax is None:
            fig, ax = plt.subplots()
        data = self.get_sasImage(filename=filename, frame=frame)
        combined_mask = np.zeros(data.shape, dtype=bool)
        if mask is not None:
            combined_mask |= np.asarray(mask, dtype=bool)
        if mask_above is not None:
            combined_mask |= data > mask_above
        if reject_outliers:
            med = np.median(data[~combined_mask])
            mad = np.median(np.abs(data[~combined_mask] - med))
            if mad > 0:
                combined_mask |= np.abs(data - med) > (outlier_sigma * mad)
        img = np.ma.array(data, mask=combined_mask)
        cmap = cm.plasma.copy()
        cmap.set_bad("red")
        im = ax.matshow(
            img,
            cmap=cmap,
            origin="lower",
            norm=LogNorm(vmin=vmin, vmax=vmax),
            **kwargs,
        )
        ax.grid(False)
        return _colorbar(im)

    def smooth_data(self, file_path=None, out_path=None):
        if file_path is None:
            file_path = self.get_filename()
        if out_path is None:
            out_path = self.get_workdir()
        SCRIPTS = files("jolymer.scripts")
        script_path = str(SCRIPTS / 'smooth-saxs-curve.sh')
        result = subprocess.run(['bash', script_path, '-f', file_path],
                                cwd=out_path)
        return result

    def plot_data(self, label=None, scale=1, buf=False,
                  linear_shift=0, path=None, **kwargs):
        df = self.get_data(path=path).copy()
        if buf==True:
            df = self.get_averaged(buf=True).copy()
        if 'ax' in kwargs:
            ax = kwargs['ax']
            kwargs.pop('ax')
        else:
            fig, ax = plt.subplots()
            ax.set_xlabel('$q$ [1/nm]')
            ax.set_ylabel('$I$ [1/cm]')
        if 'shift' in kwargs:
            scale = kwargs['shift']
            kwargs.pop('shift')
        if 'marker' in kwargs:
            marker=kwargs['marker']
            kwargs.pop('marker')
        else:
            marker = self.marker
        if 'linestyle' in kwargs:
            linestyle=kwargs['linestyle']
            kwargs.pop('linestyle')
        else:
            linestyle = self.linestyle
        if 'elinewidth' in kwargs:
            elinewidth=kwargs['elinewidth']
            kwargs.pop('elinewidth')
        else:
            elinewidth = 1.0
        if 'color' not in kwargs:
            kwargs['color'] = self.color
        unit = self.angular_unit
        if 'unit' in kwargs:
            unit = kwargs.pop('unit')
        if 'angular_unit' in kwargs:
            unit = kwargs.pop('angular_unit')
        str_unit = 'not assigned'
        if unit == 'nm':
            str_unit ='$\\mathrm{nm^{-1}}$'
            if self.angular_unit == 'A':
                df.q = df.q * 10
        if unit == 'A':
            str_unit ='$\\mathrm{\\AA^{-1}}$'
            if self.angular_unit == 'nm':
                df.q = df.q / 10
        every_n = 1
        if 'every_n' in kwargs:
            every_n = kwargs.pop('every_n')
        df = df[::every_n]
        markers, caps, bars = ax.errorbar(df.q, (df.I+linear_shift)*scale, df.err_I*scale,
                                          marker=marker, linestyle=linestyle,
                                          label=label, elinewidth=elinewidth,  **kwargs)
        # [bar.set_alpha(0.2) for bar in bars]
        ax.set_xlabel(f'q [{str_unit}]')
        ax.set_ylabel('Intensity [cm$^{-1}$]')
        ax.set_xscale('log')
        ax.set_yscale('log')
        return ax

    def plot_kratky(self, label=None, scale=1, buf=False, **kwargs):
        df = self.get_data()
        if buf==True:
            df = self.get_averaged(buf=True)
        if 'ax' in kwargs:
            ax = kwargs['ax']
            kwargs.pop('ax')
        else:
            fig, ax = plt.subplots()
            ax.set_xlabel('$q$ [1/nm]')
            ax.set_ylabel('$I$ [1/cm]')
        if 'shift' in kwargs:
            scale = kwargs['shift']
            kwargs.pop('shift')
        else:
            shift=self.shift
        if 'marker' in kwargs:
            marker=kwargs['marker']
            kwargs.pop('marker')
        else:
            marker = self.marker
        if 'linestyle' in kwargs:
            linestyle=kwargs['linestyle']
            kwargs.pop('linestyle')
        else:
            linestyle=''
        if 'color' not in kwargs:
            kwargs['color'] = self.color

        markers, caps, bars = ax.errorbar(df.q, df.I*df.q*df.q*scale, df.err_I*df.q*df.q*scale,
                                          marker=marker, linestyle=linestyle,
                                          label=label, elinewidth=1.0,  **kwargs)
        ax.set_xlabel(f'q [{self.str_angular_unit}]')
        ax.set_ylabel('Intensity $\\cdot q^2$ [A.U.]')
        return ax

    def get_workdir(self, base: str | Path | None = None) -> Path:
        return Path(base) if base else Path.cwd() / "workdirs" / self.name

    def make_workdir(self, dirname=None) -> Path:
        dirname = Path(dirname) if dirname else self.get_workdir()
        dirname.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(self.get_filename(), dirname / "data.dat")
        return dirname

    @staticmethod
    def get_crysol(path):
        df = pd.read_csv(path, skiprows=2, sep=r'\s+',
                         names=['q', 'I', 'err_I', 'fit'])
        return df

    @staticmethod
    def get_chi2(df, df_fit):
        if 'fit' in df_fit.keys():
            fit = df_fit.fit
        else:
            fit = df_fit.I
            # print('df_fit.I used because no df_fit.fit was found')
        data = df.I
        err_data = df.err_I
        chi2 = np.sum(((data - fit) / err_data)**2 /
                             (len(df) - 1))
        return chi2

    @staticmethod
    def load_data_without_nan_rows(path, **kwargs):
        with tempfile.NamedTemporaryFile(mode="w", delete=False) as tmp:
            tmp_path = tmp.name
            try:
                with open(path, "r") as f:
                    for line in f:
                        # Skip lines that are pure NaN data rows
                        if line.strip().startswith("NaN"):
                            continue
                        tmp.write(line)
            except Exception as e:
                print('path:', path)
                print("e", e)
        try:
            data = sasmodels_data.load_data(tmp_path, **kwargs)
        finally:
            os.remove(tmp_path)
        return data

    @staticmethod
    def load_autorg(path, dt=2.1):
        import re
        rows = []
        pattern = re.compile(r"(\d+)\.dat")
        with open(path, "r") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("Rg"):
                    continue
                parts = line.split()
                rg = float(parts[0])
                stdev = parts[1]
                i0 = float(parts[2])
                guinier = " ".join(parts[3:8])
                quality = parts[8] if len(parts) > 8 else None
                file = parts[-1]
                m = pattern.search(file)
                x = int(m.group(1)) if m else None
                rows.append({
                    "x": x,
                    "time": x * dt if x is not None else None,
                    "Rg": rg,
                    "stdev": stdev,
                    "I0": i0,
                    "file": file
                })
        df = pd.DataFrame(rows)
        df = df.sort_values("x").reset_index(drop=True)
        return df

    def scale_and_offset_fit(self, df_ref, df_scale, scale=None, offset=None,
                             bounds=((-np.inf, -np.inf), (np.inf, np.inf)),
                             qmin=0, qmax=np.inf):
        """Fit I_ref ≈ scale * I_scale + offset on the overlapping q range.
        If return_full=True, return the entire rescaled df_scale, with
        residuals only populated in the fitting overlap.
        """
        from scipy.optimize import lsq_linear
        # Restrict fitting data to requested q range
        s = df_scale[
            (df_scale.q >= qmin) & (df_scale.q <= qmax)
        ].sort_values("q")
        if s.empty:
            raise ValueError("No df_scale points within qmin/qmax.")
        ref = df_ref[
            (df_ref.q >= s.q.min()) &
            (df_ref.q <= s.q.max())
        ].sort_values("q")
        if ref.empty:
            raise ValueError("No overlapping q range.")
        q = ref.q.to_numpy()
        I_s = np.interp(q, s.q, s.I)
        sigma = ref.err_I.to_numpy()
        y = ref.I.to_numpy().copy()
        cols, free, lb, ub = [], [], [], []
        if scale is None:
            cols.append(I_s)
            free.append("scale")
            lb.append(bounds[0][0])
            ub.append(bounds[1][0])
        else:
            y -= scale * I_s
        if offset is None:
            cols.append(np.ones_like(q))
            free.append("offset")
            lb.append(bounds[0][1])
            ub.append(bounds[1][1])
        else:
            y -= offset
        best = {"scale": scale, "offset": offset}
        err = {"scale": None, "offset": None}
        if free:
            A = np.column_stack(cols) / sigma[:, None]
            sol = lsq_linear(A, y / sigma, bounds=(lb, ub))
            cov = np.linalg.pinv(A.T @ A)
            for name, val, e in zip(free, sol.x, np.sqrt(np.diag(cov))):
                best[name], err[name] = val, e
        # Calculate fit and residuals over overlap
        model = best["scale"] * I_s + best["offset"]
        res = (ref.I.to_numpy() - model) / sigma
        dof = len(q) - len(free)
        out = pd.DataFrame({'q': q, "I": model, "err_I": best["scale"]*sigma, "res": res})
        df_scaled = df_scale.copy()
        df_scaled.I = best["offset"] + df_scaled.I * best["scale"]
        df_scaled.err_I = df_scaled.err_I * best["scale"]
        return {
            "df": out,
            "df_ref": ref,
            "df_scaled": df_scaled,
            "scale": best["scale"],
            "offset": best["offset"],
            "err_scale": err["scale"],
            "err_offset": err["offset"],
            "chi2": float(np.sum(res**2) / dof) if dof > 0 else np.nan
        }

    def get_rg(self, df=None, qmin=0, qmax=10,
               diagnostics=False,
               plot=False, Rg0=1, I00=None, ax=None,
               bounds=((0, 0), (np.inf, np.inf)),
               plot_kwargs=None,
               min_points=10, max_qrg=1.3,
               max_chi2=2.0, **kwargs):
        if df is None:
            df = self.get_data()
        # Prepare data
        datadf = df.copy()
        datadf = datadf[
            (datadf.q > qmin) &
            (datadf.q < qmax) &
            (datadf.I > 0) &
            (datadf.err_I > 0)
        ]
        datadf = datadf.replace([np.inf, -np.inf], np.nan)
        datadf = datadf.dropna(subset=['q', 'I', 'err_I'])
        datadf = datadf.sort_values('q')
        q = datadf.q.to_numpy()
        I = datadf.I.to_numpy()
        err_I = datadf.err_I.to_numpy()
        n = len(q)
        if n < min_points:
            print(f"Not enough points for Guinier fit: {n}")
            outdict = {
                'Rg': np.nan,
                'err_Rg': np.nan,
                'I0': np.nan,
                'err_I0': np.nan,
                'chi2': np.nan,
                'qmin_fit': q,
                'qmax_fit': q,
                'qRg': np.nan,
                'n_points': n
            }
            return outdict
        # Linearized Guinier equation:
        # ln(I) = intercept + slope * q^2
        x = q**2
        y = np.log(I)
        sigma = err_I / I
        w = 1 / sigma**2
        # Cumulative sums for fast weighted linear regression
        def cumsum(a):
            return np.concatenate(([0.], np.cumsum(a)))
        sw   = cumsum(w)
        sx   = cumsum(w * x)
        sy   = cumsum(w * y)
        sxx  = cumsum(w * x**2)
        sxy  = cumsum(w * x * y)
        syy  = cumsum(w * y**2)
        best = None
        n_search = min(n, 50)
        for i in range(n_search - min_points + 1):
            j = np.arange(i + min_points, n_search + 1)
            # Weighted sums for all intervals starting at i
            W   = sw[j]  - sw[i]
            X   = sx[j]  - sx[i]
            Y   = sy[j]  - sy[i]
            XX  = sxx[j] - sxx[i]
            XY  = sxy[j] - sxy[i]
            YY  = syy[j] - syy[i]
            # Weighted linear regression
            denom = W * XX - X**2
            valid = denom > 0
            if not np.any(valid):
                continue
            slope = (W * XY - X * Y) / denom
            intercept = (Y - slope * X) / W
            # Guinier parameters
            valid &= slope < 0
            Rg = np.full(len(j), np.nan)
            Rg[valid] = np.sqrt(-3 * slope[valid])
            I0 = np.exp(intercept)
            # Weighted residual sum of squares
            chi2 = (
                YY
                + intercept**2 * W
                + slope**2 * XX
                + 2 * intercept * slope * X
                - 2 * intercept * Y
                - 2 * slope * XY
            )
            dof = j - i - 2
            redchi2 = chi2 / dof
            # Guinier validity criterion
            qRg = q[j - 1] * Rg
            # Parameter bounds
            valid &= (
                (Rg >= bounds[0][0]) &
                (Rg <= bounds[1][0]) &
                (I0 >= bounds[0][1]) &
                (I0 <= bounds[1][1])
            )
            valid &= qRg <= max_qrg
            if max_chi2 is not None:
                valid &= redchi2 <= max_chi2
            if not np.any(valid):
                continue
            # Prefer the longest interval, then lowest reduced chi2
            candidates = np.where(valid)[0]
            k = candidates[
                np.lexsort((redchi2[candidates], -dof[candidates]))[0]
            ]
            candidate = (
                dof[k] + 2,
                redchi2[k],
                i,
                j[k],
                slope[k],
                intercept[k]
            )
            if (best is None or
                candidate[0] > best[0] or
                (candidate[0] == best[0] and
                 candidate[1] < best[1])):
                best = candidate
        if best is None:
            if diagnostics:
                print("\n========== GUINIER DIAGNOSTICS ==========")
                print(f"Number of valid data points: {n}")
                print(f"min_points: {min_points}")
                print(f"max_qrg: {max_qrg}")
                print(f"max_chi2: {max_chi2}")
                # Test every interval and retain its best result
                candidates = []
                for i0 in range(min(n, 50) - min_points + 1):
                    for j0 in range(i0 + min_points, min(n, 50) + 1):
                        xx = x[i0:j0]
                        yy = y[i0:j0]
                        ww = w[i0:j0]
                        W0 = ww.sum()
                        xm = np.sum(ww * xx) / W0
                        ym = np.sum(ww * yy) / W0
                        Sxx = np.sum(ww * (xx - xm)**2)
                        Sxy = np.sum(ww * (xx - xm) * (yy - ym))
                        if Sxx <= 0:
                            continue
                        slope0 = Sxy / Sxx
                        intercept0 = ym - slope0 * xm
                        if slope0 >= 0:
                            continue
                        rg0 = np.sqrt(-3 * slope0)
                        i00 = np.exp(intercept0)
                        residual = yy - (intercept0 + slope0 * xx)
                        chi0 = np.sum(ww * residual**2) / (j0 - i0 - 2)
                        qrg0 = q[j0 - 1] * rg0
                        candidates.append({
                            "i": i0,
                            "j": j0,
                            "n": j0-i0,
                            "Rg": rg0,
                            "I0": i00,
                            "chi2": chi0,
                            "qRg": qrg0,
                            "bounds": (
                                bounds[0][0] <= rg0 <= bounds[1][0]
                                and bounds[0][1] <= i00 <= bounds[1][1]
                            ),
                            "qrg_ok": qrg0 <= max_qrg,
                            "chi2_ok": (
                                max_chi2 is None or chi0 <= max_chi2
                            )
                        })
                if candidates:
                    # Best candidates by chi2, regardless of acceptance
                    candidates.sort(key=lambda c: c["chi2"])
                    print("\nBest 10 candidate intervals:")
                    for c in candidates[:10]:
                        print(
                            f"q={q[c['i']]:.5g}-{q[c['j']-1]:.5g} "
                            f"n={c['n']:3d} "
                            f"Rg={c['Rg']:8.3f} "
                            f"qRg={c['qRg']:.3f} "
                            f"chi2={c['chi2']:.3f} "
                            f"bounds={c['bounds']} "
                            f"qRg_ok={c['qrg_ok']} "
                            f"chi2_ok={c['chi2_ok']}"
                        )
                    # Plot data and best candidate
                    import matplotlib.pyplot as plt
                    fig, axes = plt.subplots(2, 1, figsize=(9, 8))
                    ax1, ax2 = axes
                    ax1.errorbar(q, I, yerr=err_I, fmt='.', alpha=0.6)
                    ax1.set_yscale('log')
                    ax1.set_xlabel('q')
                    ax1.set_ylabel('I(q)')
                    ax2.errorbar(
                        x, y, yerr=sigma, fmt='.', alpha=0.5,
                        label='Data'
                    )
                    for c in candidates[:5]:
                        sl = slice(c["i"], c["j"])
                        xx = x[sl]
                        yy = (
                            np.log(c["I0"])
                            - c["Rg"]**2 * xx / 3
                        )
                        ax2.plot(
                            xx, yy,
                            label=f"Rg={c['Rg']:.2f}, chi2={c['chi2']:.2f}"
                        )
                    ax2.set_xlabel('q²')
                    ax2.set_ylabel('ln(I)')
                    ax2.legend()
                    plt.tight_layout()
                    plt.show()
                else:
                    print("No negative-slope candidate intervals found.")
                print("=========================================\n")
            print("No acceptable Guinier range found.")
            return {
                'Rg': np.nan,
                'err_Rg': np.nan,
                'I0': np.nan,
                'err_I0': np.nan,
                'chi2': np.nan,
                'qmin_fit': q,
                'qmax_fit': q,
                'qRg': np.nan,
                'n_points': n
            }
        # Extract best fit
        npoints, redchi2, i, j, slope, intercept = best
        fitdf = datadf.iloc[i:j]
        qfit = q[i:j]
        Ifit = I[i:j]
        Rg = np.sqrt(-3 * slope)
        I0 = np.exp(intercept)
        # Parameter uncertainties from weighted least squares
        W = sw[j] - sw[i]
        X = sx[j] - sx[i]
        XX = sxx[j] - sxx[i]
        cov = np.linalg.pinv(
            np.array([[W, X], [X, XX]])
        )
        err_slope = np.sqrt(cov[1, 1])
        err_intercept = np.sqrt(cov[0, 0])
        err_Rg = 3 / (2 * Rg) * err_slope
        err_I0 = I0 * err_intercept
        if redchi2 > 2:
            print("Warning: get_rg: chi2 = ", redchi2)
        outdict = {
            'Rg': Rg,
            'err_Rg': err_Rg,
            'I0': I0,
            'err_I0': err_I0,
            'chi2': redchi2,
            'qmin_fit': qfit[0],
            'qmax_fit': qfit[-1],
            'qRg': qfit[-1] * Rg,
            'n_points': npoints
        }
        # Plot
        if plot:
            if ax is None:
                if plot_kwargs is None:
                    plot_kwargs = {}
                ax = self.plot_data(**plot_kwargs)
            qplot = np.linspace(qfit[0], qfit[-1], 100)
            Iplot = I0 * np.exp(-(Rg * qplot)**2 / 3)
            ax.plot(qplot, Iplot, '-.', label='Guinier fit')
        return outdict

