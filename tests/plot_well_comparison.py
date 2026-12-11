#!/usr/bin/env python3

# Generates a PDF with plots of all summary curves from a reference
# case and a 'new' simulation.

import argparse
from filelock import FileLock
from functools import wraps
import matplotlib.pyplot as plt
from matplotlib.dates import DateFormatter
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from opm.io.ecl import ESmry
import os
import pickle
import sys


def with_file_lock(method):
    @wraps(method)
    def wrapper(self, *args, **kwargs):
        with FileLock(self.lock_file):
            return method(self, *args, **kwargs)

    return wrapper


# Timing, solver and control-mode vectors: plotted, but they do not rank a test
UNRANKED_VECTORS = {
    'DAY', 'MONTH', 'YEAR',
    'ELAPSED', 'TCPU', 'TCPUDAY', 'TCPUTS', 'TELAPLIN', 'TIMESTEP', 'STEPTYPE',
    'NEWTON', 'NLINEARS', 'NLINSMIN', 'NLINSMAX', 'MLINEARS', 'MSUMLINS', 'MSUMNEWT',
    'WMCTL', 'GMCTL', 'GMCTP', 'GMCTW', 'GMCTG', 'FMCTP', 'FMCTW', 'FMCTG',
}

# Ratios of rates, as the start of the mnemonic after its leading F, G, W or C
# (and L for local grids), so that history (WCTH) and completion (WCTL)
# variants are included
RATIO_STEMS = ('WCT', 'GOR', 'OGR', 'WGR', 'GLR')

# Summary times are float32 days, so the two runs may store a time a few units
# in the last place apart
TIME_RTOL = 2.5e-7

# A curve scoring above this counts as changed when tests with equal scores
# are ordered by how many curves changed
CHANGED_CURVE_SCORE = 0.1


class WellComparisonManager:
    def __init__(self, max_devs_file='max_devs.pkl', lock_file='max_devs.lck', abs_tol=2e-2):
        self.max_devs_file = max_devs_file
        self.lock_file = lock_file
        self.abs_tol = abs_tol
        plt.rcParams['font.size'] = 8

    @staticmethod
    def _is_curve_key(key):
        return key not in ('TIME', 'YEARS')

    @staticmethod
    def _is_ranked_key(key):
        return key.split(':')[0] not in UNRANKED_VECTORS

    @staticmethod
    def _holds_over_step(key, unit):
        # Rates and their ratios hold over the step that ends at their time,
        # while totals and state values such as pressures change within it.
        is_rate = any(f'/{t}' in unit.upper() for t in ('DAY', 'HR'))
        mnemonic = key.split(':')[0].removeprefix('L')
        return is_rate or mnemonic[1:].startswith(RATIO_STEMS)

    @staticmethod
    def _nearest(times, onto):
        idx = np.searchsorted(onto, times)
        lower = np.maximum(idx - 1, 0)
        upper = np.minimum(idx, len(onto) - 1)
        return np.where(times - onto[lower] <= onto[upper] - times, lower, upper)

    @classmethod
    def _snap(cls, times, onto):
        # Move a time onto the other run's time when each is the other's
        # nearest and they differ only by rounding
        if len(times) == 0 or len(onto) == 0:
            return times
        nearest = cls._nearest(times, onto)
        mutual = cls._nearest(onto, times)[nearest] == np.arange(len(times))
        close = np.abs(onto[nearest] - times) <= TIME_RTOL * np.abs(times) + 1e-3
        return np.where(mutual & close, onto[nearest], times)

    @staticmethod
    def _on_grid(times, values, grid, holds_over_step):
        if holds_over_step:
            idx = np.minimum(np.searchsorted(times, grid, side='left'), len(times) - 1)
            return values[idx]
        return np.interp(grid, times, values)

    def _deviation(self, ref, sim, ref_times, sim_times, grid, holds_over_step):
        # Largest difference over time beyond the absolute tolerance, relative
        # to the larger of the two curves. NaN or infinity in either run ranks first.
        if not (np.isfinite(ref).all() and np.isfinite(sim).all()):
            return float('inf')

        scale = max(np.max(np.abs(ref)), np.max(np.abs(sim)))
        if scale < self.abs_tol:
            return 0.0

        ref_on_grid = self._on_grid(ref_times, np.asarray(ref), grid, holds_over_step)
        sim_on_grid = self._on_grid(sim_times, np.asarray(sim), grid, holds_over_step)
        diff = np.max(np.abs(ref_on_grid - sim_on_grid))
        return float(max(diff - self.abs_tol, 0.0) / scale)

    @staticmethod
    def _has_nonzero_data(values):
        return len(values) > 0 and np.any(values)

    def _write_pdf(self, test_name, plot_entries):
        if not plot_entries:
            print(f"No summary curves to plot for {test_name}")
            return

        with PdfPages(f'{test_name}.pdf') as pdf:
            for entry in plot_entries:
                fig, ax = plt.subplots()
                for series in entry['series']:
                    ax.plot(series['time'], series['values'], **series['style'])

                ax.legend(entry['legend'])
                plt.title(entry['name'])

                if entry['unit']:
                    plt.ylabel(entry['unit'])

                myFmt = DateFormatter("%Y-%b")
                ax.xaxis.set_major_formatter(myFmt)
                ax.xaxis.set_major_locator(plt.MaxNLocator(20))
                plt.grid()
                fig.autofmt_xdate()
                fig.savefig(pdf, format='pdf')
                plt.close(fig)

    @with_file_lock
    def _update_max_deviation(self, test_name, deviation_value, changed_curves):
        if os.path.exists(self.max_devs_file):
            try:
                with open(self.max_devs_file, 'rb') as f:
                    max_deviations = pickle.load(f)
            except (EOFError, pickle.UnpicklingError, OSError) as err:
                print(
                    f"Cannot read ranking data from {self.max_devs_file}: {err}",
                    file=sys.stderr,
                )
                return
        else:
            max_deviations = {}

        max_deviations[test_name] = (deviation_value, changed_curves)

        with open(self.max_devs_file, 'wb') as f:
            pickle.dump(max_deviations, f)

    # Run analysis of a test.
    # Calculate the deviation for each curve
    # and generate a pdf with plots ordered according to deviation
    def run_analysis(self, ref_smspec, sim_smspec, test_name, ref_name, sim_name):
        ref_file = ESmry(ref_smspec)
        sim_file = ESmry(sim_smspec)

        ref_time = ref_file.dates()
        sim_time = sim_file.dates()

        # Compare at every time either run reported, from the later of the two
        # first times. Times count from the start, as TIME does.
        start = ref_file.start_date
        ref_secs = np.array([(v - start).total_seconds() for v in ref_time])
        sim_secs = self._snap(np.array([(v - start).total_seconds() for v in sim_time]), ref_secs)
        grid = np.union1d(ref_secs, sim_secs)
        ends_differ = False
        if len(ref_secs) > 0 and len(sim_secs) > 0:
            grid = grid[grid >= max(ref_secs[0], sim_secs[0])]
            ends_differ = ref_secs[-1] != sim_secs[-1]

        ref_curve_names = {key for key in ref_file.keys() if self._is_curve_key(key)}
        sim_curve_names = {key for key in sim_file.keys() if self._is_curve_key(key)}
        curve_names = ref_curve_names | sim_curve_names

        deviation = {}
        one_sided = []
        curve_data = {}
        for curve_name in sorted(curve_names):
            try:
                ref = ref_file[curve_name] if curve_name in ref_curve_names else None
                sim = sim_file[curve_name] if curve_name in sim_curve_names else None
            except Exception:
                continue

            curve_data[curve_name] = (ref, sim)

            # A curve in only one of the files has nothing to compare against.
            # It is plotted after the compared curves and does not rank the test.
            if ref is None or sim is None:
                values = sim if ref is None else ref
                if self._has_nonzero_data(values):
                    one_sided.append(curve_name)
                continue

            if len(ref) == 0 and len(sim) == 0:
                continue
            if len(ref) == 0 or len(sim) == 0:
                deviation[curve_name] = float('inf')
                continue

            if not (np.any(ref) or np.any(sim)):
                continue

            holds_over_step = self._holds_over_step(curve_name, ref_file.units(curve_name))
            deviation[curve_name] = self._deviation(ref, sim, ref_secs, sim_secs, grid, holds_over_step)

        def by_deviation(names):
            return sorted(names, key=lambda x: deviation[x], reverse=True)

        ranked = [name for name in deviation if self._is_ranked_key(name)]
        unranked = [name for name in deviation if not self._is_ranked_key(name)]

        plot_entries = []
        for curve_name in by_deviation(ranked) + by_deviation(unranked) + one_sided:
            ref, sim = curve_data[curve_name]
            series = []
            legend = []
            unit = None

            # Fixed colors: the reference is blue and the new simulation orange,
            # also when only one of them has the curve.
            if ref is not None and len(ref) > 0:
                unit = ref_file.units(curve_name)
                legend.append(ref_name)
                series.append(
                    {
                        'time': ref_time,
                        'values': ref,
                        'style': {
                            'color': 'C0',
                            'linestyle': 'dashed',
                            'linewidth': 0.5,
                            'marker': 'o',
                            'markersize': 1.0,
                        },
                    }
                )

            if sim is not None and len(sim) > 0:
                if unit is None:
                    unit = sim_file.units(curve_name)
                legend.append(sim_name)
                series.append(
                    {
                        'time': sim_time,
                        'values': sim,
                        'style': {
                            'color': 'C1',
                            'linewidth': 0.5,
                            'marker': 'x',
                            'markersize': 1.0,
                        },
                    }
                )

            if not series:
                continue

            plot_entries.append(
                {
                    'name': curve_name,
                    'unit': unit,
                    'legend': legend,
                    'series': series,
                }
            )

        self._write_pdf(test_name, plot_entries)

        # Deviation is infinite when one of the curves is empty and the other
        # is not, or when one run stopped early. This ranks the test above any
        # test with two complete runs.
        max_deviation = max((deviation[name] for name in ranked), default=0.0)
        if ends_differ:
            print(f"{test_name}: the two runs end at different times")
            max_deviation = float('inf')
        changed_curves = sum(deviation[name] > CHANGED_CURVE_SCORE for name in ranked)
        self._update_max_deviation(test_name, max_deviation, changed_curves)

    # Analyze a case where no reference solution exists.
    # Generate plots for all non-empty curves from the simulation only.
    def analyze_new_case(self, sim_smspec, test_name, sim_name):
        sim_file = ESmry(sim_smspec)
        sim_time = sim_file.dates()

        plot_entries = []
        for curve_name in sim_file.keys():
            if not self._is_curve_key(curve_name):
                continue

            try:
                sim = sim_file[curve_name]
            except Exception:
                continue

            if not self._has_nonzero_data(sim):
                continue

            plot_entries.append(
                {
                    'name': curve_name,
                    'unit': sim_file.units(curve_name),
                    'legend': [sim_name],
                    'series': [
                        {
                            'time': sim_time,
                            'values': sim,
                            'style': {
                                'color': 'C1',
                                'linewidth': 0.5,
                                'marker': 'x',
                                'markersize': 1.0,
                            },
                        }
                    ],
                }
            )

        self._write_pdf(test_name, plot_entries)

        # No reference exists, so register zero deviation for ranking.
        self._update_max_deviation(test_name, 0.0, 0)

    # Rename files to rank them according to maximum deviations
    @with_file_lock
    def reorder_files(self):
        # No case was plotted, for instance because the failed simulations
        # wrote no summary
        if not os.path.exists(self.max_devs_file):
            print("No plotted cases to rank")
            return True

        try:
            with open(self.max_devs_file, 'rb') as f:
                max_deviations = pickle.load(f)
        except (EOFError, pickle.UnpicklingError, OSError) as err:
            print(
                f"Cannot read ranking data from {self.max_devs_file}: {err}",
                file=sys.stderr,
            )
            return False

        # Scores that agree to two decimals, such as rates switching on or off
        # at about 1.0, are ordered by how many curves changed
        def rank_key(test):
            score, changed_curves = max_deviations[test]
            return (round(score, 2), changed_curves, score)

        c = 1
        for test in sorted(max_deviations, key=rank_key, reverse=True):
            src = f'{test}.pdf'
            if not os.path.exists(src):
                continue

            os.replace(src, f'{c:02d}_{test}.pdf')
            c += 1

        return True

# Main code
parser = argparse.ArgumentParser('plot_well_comparison.py')

parser.add_argument('-c', help='Name of test to process', dest='test_name')
parser.add_argument('-r', help='Reference file', dest='ref_file')
parser.add_argument('-s', help='Simulation file', dest='sim_file')
parser.add_argument('-t', help='Name for first simulation', dest='ref_name', default='Reference')
parser.add_argument('-u', help='Name for second simulation', dest='sim_name', default='New simulation')
parser.add_argument('-o', choices=['plot', 'rename'], help='Operation to do', required=True, dest='operation')
parser.add_argument('-a', type=float, default=2e-2, dest='abs_tol',
                    help='Differences up to this do not count towards the ranking')
args = parser.parse_args()
manager = WellComparisonManager(abs_tol=args.abs_tol)

if args.operation == 'plot':
    print(f"Processing {args.test_name}")
    sim_smspec = args.sim_file + '.SMSPEC'
    ref_smspec = (args.ref_file + '.SMSPEC') if args.ref_file else None

    if not os.path.exists(sim_smspec):
        print(f"Cannot process {args.test_name}: missing simulation summary {sim_smspec}", file=sys.stderr)
        sys.exit(1)

    if ref_smspec and os.path.exists(ref_smspec):
        manager.run_analysis(ref_smspec, sim_smspec, args.test_name, args.ref_name, args.sim_name)
    else:
        manager.analyze_new_case(sim_smspec, args.test_name, args.sim_name)
else:
    if not manager.reorder_files():
        sys.exit(1)
