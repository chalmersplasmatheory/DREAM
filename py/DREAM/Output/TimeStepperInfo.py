# Information about the intervals taken by the adaptive time stepper


import matplotlib.pyplot as plt
import numpy as np


OUTCOME_UNCHECKED = 0
OUTCOME_ACCEPTED  = 1
OUTCOME_REJECTED  = 2
OUTCOME_FAILED    = 3

OUTCOME_NAMES = {
    OUTCOME_UNCHECKED: 'unchecked',
    OUTCOME_ACCEPTED:  'accepted',
    OUTCOME_REJECTED:  'rejected',
    OUTCOME_FAILED:    'solver failed'
}

LIMIT_NAMES = {
    0: 'unchanged (unchecked step)',
    1: 'error',
    2: 'largest increase',
    3: 'no increase after rejection',
    4: 'largest decrease',
    5: 'upper limit after solver failure',
    6: 'dtmax',
    7: 'dtmin',
    8: 'constant step',
    9: 'reduced after solver failure'
}

# Colours (and, for the 'points' style, markers) of the quantities with the
# largest error, in order of how often they have the largest error
COLORS  = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647']
MARKERS = ['o', 's', 'D', '^', 'P', '*', 'h', 'p']
COLOR_OTHER     = '#9c9c9c'
COLOR_UNCHECKED = '#d0d0d0'
COLOR_CONNECTOR = '#c8c8c8'
COLOR_TEXT2     = '#666666'
COLOR_DARK      = '#191919'

# Number of intervals above which the 'line' style is used by default
POINTS_MAX = 300

TIME_UNITS = {'s': 1, 'ms': 1e3, 'µs': 1e6, 'us': 1e6, 'ns': 1e9}


class TimeStepperInfo:


    def __init__(self, data, output=None):
        """
        Constructor.

        :param data:   Dictionary with the 'timestepper' group of the output.
        :param output: Parent DREAMOutput object.
        """
        self.output = output

        nontriv = data['nontrivials']
        if type(nontriv) != str:
            nontriv = nontriv[:]
            if type(nontriv) == bytes:
                nontriv = nontriv.decode('utf-8')
        self.nontrivials = nontriv.split(';')[:-1]

        def arr(name, dtype):
            if name in data:
                return np.asarray(data[name][:], dtype=dtype).flatten()
            else:
                return np.zeros((0,), dtype=dtype)

        self.t        = arr('t', float)
        self.dt       = arr('dt', float)
        self.dt_next  = arr('dt_next', float)
        self.error    = arr('error', float)
        self.outcome  = arr('outcome', int)
        self.unknown  = arr('unknown', int)
        self.ir       = arr('ir', int)
        self.multiple = arr('multiple', int)
        self.limit    = arr('limit', int)

        # Extrapolation factor and the element which limited it (not in
        # outputs from before these were recorded)
        def arrOr(name, dtype, default):
            a = arr(name, dtype)
            return a if a.size == self.t.size else np.full(self.t.shape, default, dtype=dtype)

        self.theta          = arrOr('theta', float, -1)
        self.theta_unknown  = arrOr('theta_unknown', int, -1)
        self.theta_ir       = arrOr('theta_ir', int, -1)
        self.theta_multiple = arrOr('theta_multiple', int, -1)
        self.cell           = arrOr('cell', int, -1)
        self.theta_cell     = arrOr('theta_cell', int, -1)


    def __contains__(self, item):
        """
        Overrides the Python 'in' operator.
        """
        return (item in self.__dict__)


    def __getitem__(self, index):
        """
        Direct access by name to the data (e.g. 'dt' or 'error').
        """
        return self.__dict__[index]


    def __len__(self):
        """
        Number of intervals recorded.
        """
        return self.t.size


    def __repr__(self):
        """
        Convert this object to an "official" string.
        """
        return self.__str__()


    def __str__(self):
        """
        Convert this object to a string (a summary of the time steps).
        """
        return self.getSummary()


    def getQuantityName(self, i, multiple=True):
        """
        Returns the name of the quantity with the largest error in the
        interval with index ``i`` (or ``None`` for intervals without an
        error estimate). For the ion densities, the ion species is added,
        and also the charge state if ``multiple`` is ``True``.
        """
        return self._elementName(self.unknown[i], self.multiple[i], multiple)


    def getThetaQuantityName(self, i, multiple=True):
        """
        Returns the name of the quantity whose element limited the
        extrapolation factor in the interval with index ``i``: ``None`` if
        it was not limited by an element (or not extrapolated), and
        ``'model'`` if a model did not allow extrapolation in the interval.
        See :py:meth:`getQuantityName`.
        """
        if self.theta_unknown[i] == -2:
            return 'model'
        return self._elementName(self.theta_unknown[i], self.theta_multiple[i], multiple)


    def _elementName(self, unknown, m, multiple):
        """
        Name of the given non-trivial unknown, with the ion species (and
        charge state) of multiple 'm' for the ion quantities.
        """
        if unknown < 0:
            return None

        name = self.nontrivials[unknown]
        meta = self.output.ionmeta if self.output is not None else None

        perChargeState = name in ['n_i', 'n_i_abl']
        if (perChargeState or name in ['N_i', 'W_i']) and meta is not None:
            # 'n_i' and 'n_i_abl' have one multiple per charge state of each
            # ion species, 'N_i' and 'W_i' one per ion species
            for ion, Z in zip(meta.names, meta.Z):
                n = (Z+1) if perChargeState else 1
                if m < n:
                    if perChargeState and multiple:
                        return f'{name} {ion}+{m}' if m > 0 else f'{name} {ion}'
                    else:
                        return f'{name} {ion}'
                m -= n

        return name


    def getQuantityNames(self, multiple=True):
        """
        Returns an array with the name of the quantity with the largest
        error in each interval (``None`` for intervals without an error
        estimate). See :py:meth:`getQuantityName`.
        """
        return np.array([self.getQuantityName(i, multiple=multiple) for i in range(len(self))], dtype=object)


    def getMomentum(self, i, theta=False):
        """
        For kinetic unknowns, returns the momentum coordinates (e.g.
        ``(p, xi)``) of the element with the largest change in the interval
        with index ``i`` (or, if ``theta`` is ``True``, of the element which
        limited the extrapolation factor). Returns ``None`` for fluid and
        scalar unknowns.
        """
        unknown = self.theta_unknown[i] if theta else self.unknown[i]
        cell = self.theta_cell[i] if theta else self.cell[i]
        if unknown < 0 or cell < 0 or self.output is None or self.output.grid is None:
            return None

        name = self.nontrivials[unknown]
        g = self.output.grid.hottail if name == 'f_hot' else (self.output.grid.runaway if name == 'f_re' else None)
        if g is None:
            return None

        # Cells are ordered with the first momentum coordinate fastest
        p1, p2 = g.p1[:], g.p2[:]
        return (p1[cell % p1.size], p2[cell // p1.size])


    def getRadius(self, i):
        """
        Returns the radius of the element with the largest change in the
        interval with index ``i``.
        """
        if self.ir[i] < 0 or self.output is None or self.output.grid is None:
            return None
        return self.output.grid.r[self.ir[i]]


    def isChecked(self):
        """
        Returns a boolean array which is ``True`` for the intervals where
        the error was checked (accepted or rejected).
        """
        return (self.outcome == OUTCOME_ACCEPTED) | (self.outcome == OUTCOME_REJECTED)


    def getSummary(self, n=10):
        """
        Returns a summary of the time steps as a string: the number of
        intervals of each outcome, what set the time step, and the ``n``
        quantities which most often had the largest error.
        """
        if len(self) == 0:
            return 'Adaptive time stepper: no intervals recorded.'

        # End of the last accepted interval (the last intervals may have
        # been rejected, or failed, if the simulation stopped)
        kept = np.where((self.outcome == OUTCOME_ACCEPTED) | (self.outcome == OUTCOME_UNCHECKED))[0]
        tend = self.t[kept[-1]] + self.dt[kept[-1]] if kept.size > 0 else self.t[0]

        s  = 'Adaptive time stepper\n\n'
        s += f'{len(self)} intervals, t = {self.t[0]:.4e} to {tend:.4e} s\n'
        for o, name in OUTCOME_NAMES.items():
            c = np.sum(self.outcome == o)
            if c > 0:
                s += f'  {name:15s} {c:8d}\n'

        checked = np.where(self.isChecked())[0]
        if checked.size == 0:
            return s

        s += '\nNext time step set by (checked intervals):\n'
        lims, counts = np.unique(self.limit[checked], return_counts=True)
        for l, c in sorted(zip(lims, counts), key=lambda x: -x[1]):
            s += f'  {LIMIT_NAMES.get(l, str(l)):35s} {c:8d}\n'

        s += '\nLargest error (checked intervals):\n'
        s += f'  {"quantity":20s} {"accepted":>9s} {"rejected":>9s}  {"most common radius":>18s}\n'
        stats = {}
        for i in checked:
            q = self.getQuantityName(i)
            if q is None: continue
            st = stats.setdefault(q, [0, 0, []])
            st[0 if self.outcome[i] == OUTCOME_ACCEPTED else 1] += 1
            st[2].append(self.ir[i])

        for q, (a, r, irs) in sorted(stats.items(), key=lambda x: -(x[1][0]+x[1][1]))[:n]:
            # Scalar unknowns have no radius (ir = -1)
            irs = [ir for ir in irs if ir >= 0]
            if len(irs) == 0:
                rad = ''
            else:
                ir = np.bincount(irs).argmax()
                if self.output is not None and self.output.grid is not None:
                    rad = f'r = {self.output.grid.r[ir]:.3g} m'
                else:
                    rad = f'ir = {ir}'
            s += f'  {q:20s} {a:9d} {r:9d}  {rad:>18s}\n'

        # Extrapolation factor of the accepted checked intervals
        ext = np.where(self.theta >= 0)[0]
        if ext.size > 0:
            th = self.theta[ext]
            s += f'\nExtrapolation factor theta ({ext.size} extrapolated intervals):\n'
            s += f'  {"theta = 1":35s} {np.sum(th >= 1):8d}\n'
            s += f'  {"0.1 <= theta < 1":35s} {np.sum((th >= 0.1) & (th < 1)):8d}\n'
            s += f'  {"0 < theta < 0.1":35s} {np.sum((th > 0) & (th < 0.1)):8d}\n'
            s += f'  {"theta = 0":35s} {np.sum(th <= 0):8d}\n'

            lim = [i for i in ext if self.theta_unknown[i] != -1]
            if len(lim) > 0:
                s += '\nExtrapolation factor limited by:\n'
                s += f'  {"quantity":20s} {"intervals":>9s} {"median theta":>13s}  {"most common radius":>18s}\n'
                stats = {}
                for i in lim:
                    q = self.getThetaQuantityName(i)
                    st = stats.setdefault(q, [[], []])
                    st[0].append(self.theta[i])
                    st[1].append(self.theta_ir[i])

                for q, (ths, irs) in sorted(stats.items(), key=lambda x: -len(x[1][0]))[:n]:
                    irs = [ir for ir in irs if ir >= 0]
                    if len(irs) == 0:
                        rad = ''
                    else:
                        ir = np.bincount(irs).argmax()
                        if self.output is not None and self.output.grid is not None:
                            rad = f'r = {self.output.grid.r[ir]:.3g} m'
                        else:
                            rad = f'ir = {ir}'
                    s += f'  {q:20s} {len(ths):9d} {np.median(ths):13.3g}  {rad:>18s}\n'

        return s


    def summary(self, n=10):
        """
        Prints a summary of the time steps (see :py:meth:`getSummary`).
        """
        print(self.getSummary(n=n))


    ######################
    # PLOTTING

    def _prepare(self, x='time', style=None, tmin=None, tmax=None, unit=None, ncategories=8, multiple=False):
        """
        Prepare the data for the plotting routines: select the intervals in
        the time window, determine the plot style, the colour of each
        interval and the horizontal coordinates.
        """
        if x not in ['time', 'logtime', 'step']:
            raise ValueError(f"Invalid horizontal axis: '{x}'. Expected 'time', 'logtime' or 'step'.")

        sel = np.ones(len(self), dtype=bool)
        if tmin is not None: sel &= (self.t >= tmin)
        if tmax is not None: sel &= (self.t < tmax)
        idx = np.where(sel)[0]
        n = idx.size

        if n == 0:
            raise ValueError('No intervals to plot.')

        if style is None:
            style = 'points' if n <= POINTS_MAX else 'line'
        if style not in ['points', 'line']:
            raise ValueError(f"Invalid plot style: '{style}'. Expected 'points' or 'line'.")

        P = {'x': x, 'style': style, 'idx': idx, 'n': n}
        P['dt']       = self.dt[idx]
        P['error']    = np.where(self.error[idx] > 0, self.error[idx], np.nan)
        outcome       = self.outcome[idx]
        P['accepted'] = (outcome == OUTCOME_ACCEPTED)
        P['rejected'] = (outcome == OUTCOME_REJECTED)
        P['failed']   = (outcome == OUTCOME_FAILED)
        P['checked']  = P['accepted'] | P['rejected']
        P['kept']     = P['accepted'] | (outcome == OUTCOME_UNCHECKED)

        # The quantities which most often have the largest error (in the
        # whole simulation, so that zooming in does not change the colours)
        # get their own colour
        allnames = self.getQuantityNames(multiple=multiple)
        valid = self.isChecked() & (self.unknown >= 0)
        q, c = np.unique(allnames[valid].astype(str), return_counts=True)
        top = [y for _, y in sorted(zip(-c, q))][:min(ncategories, len(COLORS))]

        # Then the quantities which most often limit the extrapolation
        # factor (so that a quantity has the same colour in all panels)
        thnames = np.array([self.getThetaQuantityName(i, multiple=multiple) for i in range(len(self))], dtype=object)
        lim = (self.theta >= 0) & (self.theta_unknown >= 0)
        if np.any(lim):
            q, c = np.unique(thnames[lim].astype(str), return_counts=True)
            for y in [y for _, y in sorted(zip(-c, q))]:
                if len(top) >= min(ncategories, len(COLORS)):
                    break
                if y not in top:
                    top.append(y)

        P['theta'] = self.theta[idx]
        P['thetaNames'] = thnames[idx]

        names = allnames[idx]
        P['top']     = top
        P['qcolor']  = {y: COLORS[i] for i, y in enumerate(top)}
        P['qmarker'] = {y: MARKERS[i] for i, y in enumerate(top)}
        P['present'] = set(names[P['checked']])
        P['category'] = np.array([
            (names[k] if names[k] in P['qcolor'] else 'other') if P['checked'][k] else 'unchecked'
            for k in range(n)
        ], dtype=object)
        P['colors'] = np.array([
            P['qcolor'].get(cat, COLOR_UNCHECKED if cat == 'unchecked' else COLOR_OTHER)
            for cat in P['category']
        ], dtype=object)

        # Horizontal coordinates: start (x0) and end (x1) of each interval
        if x == 'step':
            if style == 'line':
                # Number the accepted intervals only, and place the rejected
                # and failed intervals at the accepted interval which follows
                pos = (np.cumsum(P['kept']) - P['kept']).astype(float)
                P['xlabel'] = 'Accepted interval'
            else:
                pos = np.arange(n, dtype=float)
                P['xlabel'] = 'Interval'
            P['x0'], P['x1'] = pos, pos+1
        else:
            if unit is None:
                tend = self.t[idx[-1]] + self.dt[idx[-1]]
                unit = 'ns' if tend < 1e-6 else ('µs' if tend < 1e-3 else ('ms' if tend < 1 else 's'))
            if unit not in TIME_UNITS:
                raise ValueError(f"Unrecognized time unit: '{unit}'.")
            f = TIME_UNITS[unit]
            P['x0'] = self.t[idx] * f
            P['x1'] = (self.t[idx] + self.dt[idx]) * f
            P['xlabel'] = r'Time $t$ ({})'.format(unit)

            if x == 'logtime':
                # Intervals starting at t = 0 (the first accepted interval
                # and the rejected attempts before it) are placed at half
                # the end time of the first accepted interval
                kk = np.where(P['kept'] & (P['x0'] == 0))[0]
                tz = 0.5*P['x1'][kk[0]] if kk.size > 0 else 0.5*np.min(P['x1'])
                P['x0'] = np.where(P['x0'] > 0, P['x0'], tz)

        return P


    def _finishAxes(self, ax, P, xlabel=True):
        """
        Common styling of the axes.
        """
        if P['x'] == 'logtime':
            ax.set_xscale('log')
        if xlabel:
            ax.set_xlabel(P['xlabel'])
        ax.grid(True, color='#ececec', lw=0.8)
        ax.set_axisbelow(True)
        for s in ['top', 'right']:
            ax.spines[s].set_visible(False)


    def plotTimeStep(self, ax=None, show=None, x='time', style=None, tmin=None, tmax=None,
                     unit=None, ncategories=8, multiple=False, legend=True, **kwargs):
        """
        Plot the time step of each interval, coloured by the quantity with
        the largest error.

        With ``style='points'``, every checked interval is a point (a cross
        if it was rejected), and intervals where the solver failed are
        triangles. With ``style='line'``, the time step of the accepted
        intervals is a line, with one horizontal segment per interval
        (rejected and failed intervals are shown by :py:meth:`plotRejected`).

        :param ax:          Matplotlib axes object to use for plotting.
        :param show:        If ``True``, shows the plot immediately via a call to ``matplotlib.pyplot.show()`` with ``block=False``. If ``None``, this is interpreted as ``True`` if ``ax`` is also ``None``.
        :param x:           What to plot along the horizontal axis: the
                            start time of each interval ('time'), the time
                            on a logarithmic axis ('logtime', which spreads
                            out the short time steps at the start of the
                            simulation), or the interval number ('step',
                            which spreads out all short time steps).
        :param style:       'points' or 'line'. Default: 'points' for at
                            most 300 intervals, and 'line' otherwise.
        :param tmin:        Only plot intervals starting at or after this time (s).
        :param tmax:        Only plot intervals starting before this time (s).
        :param unit:        Time unit ('s', 'ms', 'µs' or 'ns'). Chosen
                            from the simulation time if not given.
        :param ncategories: Number of quantities to give their own colour
                            (the most common ones, at most 8); the rest are
                            grey. With ``style='points'``, each of them also
                            has its own marker.
        :param multiple:    Whether to distinguish the ion charge states.
        :param legend:      Whether to draw a legend.
        :param kwargs:      Passed on to the matplotlib function drawing
                            the time steps (``scatter`` for 'points',
                            ``LineCollection`` for 'line').

        :return: a matplotlib axis object.
        """
        from matplotlib.collections import LineCollection
        from matplotlib.lines import Line2D

        P = kwargs.pop('_prepared', None) or self._prepare(x=x, style=style, tmin=tmin, tmax=tmax, unit=unit, ncategories=ncategories, multiple=multiple)

        if ax is None:
            ax = plt.axes()
            if show is None:
                show = True

        dt, x0, x1, colors = P['dt'], P['x0'], P['x1'], P['colors']
        kept, accepted, rejected, failed = P['kept'], P['accepted'], P['rejected'], P['failed']

        if P['style'] == 'points':
            ax.plot(x0[kept], dt[kept], color=COLOR_CONNECTOR, lw=1, zorder=1)

            for cat in P['top'] + ['other']:
                m = (P['category'] == cat)
                col = P['qcolor'].get(cat, COLOR_OTHER)
                mk  = P['qmarker'].get(cat, 'o')
                if np.any(m & accepted):
                    ax.scatter(x0[m & accepted], dt[m & accepted], **{'s': 14, 'color': col, 'marker': mk, 'zorder': 3, 'linewidths': 0, **kwargs})
                if np.any(m & rejected):
                    ax.scatter(x0[m & rejected], dt[m & rejected], **{'s': 30, 'color': col, 'marker': 'x', 'zorder': 3, 'linewidths': 1.2, **kwargs})

            unchecked = (P['category'] == 'unchecked') & kept
            if np.any(unchecked):
                ax.scatter(x0[unchecked], dt[unchecked], s=8, color=COLOR_UNCHECKED, zorder=2, linewidths=0)

            if np.any(failed):
                ax.scatter(x0[failed], dt[failed], s=30, marker='v', facecolors='none', edgecolors=COLOR_DARK, linewidths=1, zorder=4)
        else:
            # One horizontal segment per accepted interval, joined by thin
            # grey connectors
            k = np.where(kept)[0]
            seg = [[(x0[j], dt[j]), (x1[j], dt[j])] for j in k]
            ax.add_collection(LineCollection(seg, **{'colors': list(colors[k]), 'linewidths': 2, 'zorder': 3, 'capstyle': 'projecting', **kwargs}))
            con = [[(x1[k[j]], dt[k[j]]), (x0[k[j+1]], dt[k[j+1]])] for j in range(k.size-1)]
            ax.add_collection(LineCollection(con, colors=COLOR_CONNECTOR, linewidths=0.8, zorder=2))
            ax.autoscale_view()

        # (with the 'line' style, nothing is drawn if no interval was accepted)
        if P['style'] == 'points' or np.any(kept):
            ax.set_yscale('log')
        ax.set_ylabel(r'Time step $\Delta t$ (s)')
        self._finishAxes(ax, P)

        if legend:
            handles = []
            for y in P['top']:
                if y not in P['present']:
                    continue
                if P['style'] == 'line':
                    handles.append(Line2D([], [], color=P['qcolor'][y], lw=2, label=y))
                else:
                    handles.append(Line2D([], [], color=P['qcolor'][y], marker=P['qmarker'][y], ls='none', ms=4, label=y))
            if np.any(P['category'] == 'other'):
                if P['style'] == 'line':
                    handles.append(Line2D([], [], color=COLOR_OTHER, lw=2, label='other'))
                else:
                    handles.append(Line2D([], [], color=COLOR_OTHER, marker='o', ls='none', ms=4, label='other'))
            if np.any((P['category'] == 'unchecked') & kept):
                if P['style'] == 'line':
                    handles.append(Line2D([], [], color=COLOR_UNCHECKED, lw=2, label='not checked'))
                else:
                    handles.append(Line2D([], [], color=COLOR_UNCHECKED, marker='o', ls='none', ms=3, label='not checked'))
            if P['style'] == 'points':
                if np.any(rejected):
                    handles.append(Line2D([], [], color=COLOR_TEXT2, marker='x', ls='none', ms=6, label='rejected'))
                if np.any(failed):
                    handles.append(Line2D([], [], color=COLOR_DARK, marker='v', mfc='none', ls='none', ms=6, label='solver failed'))

            if len(handles) > 0:
                lkw = dict(handles=handles, frameon=False, fontsize='small', loc='lower left',
                    bbox_to_anchor=(0, 1.0), ncol=min(len(handles), 6), handlelength=1.5,
                    title='Largest error:', title_fontsize='small')
                try:
                    ax.legend(alignment='left', **lkw)
                except TypeError:
                    # 'alignment' requires matplotlib >= 3.6
                    ax.legend(**lkw)

        if show:
            plt.show(block=False)

        return ax


    def plotRejected(self, ax=None, show=None, x='time', style=None, tmin=None, tmax=None,
                     unit=None, ncategories=8, multiple=False, **kwargs):
        """
        Plot the rejected intervals (top row, coloured by the quantity with
        the largest error) and the intervals where the solver failed
        (bottom row) as ticks. Mainly intended as a strip below the time
        step drawn by :py:meth:`plotTimeStep` with ``style='line'``. See
        :py:meth:`plotTimeStep` for the parameters.

        :param kwargs: Passed on to ``matplotlib.axes.Axes.vlines``.

        :return: a matplotlib axis object.
        """
        P = kwargs.pop('_prepared', None) or self._prepare(x=x, style=style, tmin=tmin, tmax=tmax, unit=unit, ncategories=ncategories, multiple=multiple)

        if ax is None:
            ax = plt.axes()
            if show is None:
                show = True

        rejected, failed = P['rejected'], P['failed']
        x0 = P['x0']
        if np.any(rejected):
            ax.vlines(x0[rejected], 0.55, 1.0, **{'colors': list(P['colors'][rejected]), 'linewidths': 0.8, **kwargs})
        if np.any(failed):
            ax.vlines(x0[failed], 0.0, 0.45, **{'colors': COLOR_DARK, 'linewidths': 0.8, **kwargs})

        ax.set_ylim(0, 1)
        ax.set_yticks([0.225, 0.775])
        ax.set_yticklabels([f'failed ({np.sum(failed)})', f'rejected ({np.sum(rejected)})'], fontsize='x-small')
        ax.tick_params(axis='y', length=0)
        if P['x'] == 'logtime':
            ax.set_xscale('log')
        for s in ['top', 'right', 'left']:
            ax.spines[s].set_visible(False)

        if show:
            plt.show(block=False)

        return ax


    def plotError(self, ax=None, show=None, x='time', style=None, tmin=None, tmax=None,
                  unit=None, ncategories=8, multiple=False, **kwargs):
        """
        Plot the largest error relative to its tolerance in each checked
        interval, coloured by the quantity with that error. With
        ``style='line'``, only the largest error of groups of consecutive
        checked intervals is plotted (at most about 300 points). See
        :py:meth:`plotTimeStep` for the parameters.

        :param kwargs: Passed on to ``matplotlib.axes.Axes.scatter``.

        :return: a matplotlib axis object.
        """
        P = kwargs.pop('_prepared', None) or self._prepare(x=x, style=style, tmin=tmin, tmax=tmax, unit=unit, ncategories=ncategories, multiple=multiple)

        if ax is None:
            ax = plt.axes()
            if show is None:
                show = True

        error, x0, colors = P['error'], P['x0'], P['colors']
        accepted, rejected, checked = P['accepted'], P['rejected'], P['checked']

        if P['style'] == 'points':
            for cat in P['top'] + ['other']:
                m = (P['category'] == cat)
                col = P['qcolor'].get(cat, COLOR_OTHER)
                mk  = P['qmarker'].get(cat, 'o')
                if np.any(m & accepted):
                    ax.scatter(x0[m & accepted], error[m & accepted], **{'s': 14, 'color': col, 'marker': mk, 'zorder': 3, 'linewidths': 0, **kwargs})
                if np.any(m & rejected):
                    ax.scatter(x0[m & rejected], error[m & rejected], **{'s': 30, 'color': col, 'marker': 'x', 'zorder': 3, 'linewidths': 1.2, **kwargs})
        else:
            # Largest value of groups of consecutive checked intervals,
            # plotted at the centre of each group
            c = np.where(checked & np.isfinite(error))[0]
            if c.size > 0:
                w = max(1, int(np.ceil(c.size / POINTS_MAX)))
                ng = int(np.ceil(c.size / w))
                gx, gy, gc = [], [], []
                for g in range(ng):
                    cc = c[g*w:(g+1)*w]
                    j = cc[np.argmax(error[cc])]
                    if P['x'] == 'logtime':
                        gx.append(np.sqrt(x0[cc[0]] * x0[cc[-1]]))
                    else:
                        gx.append(0.5*(x0[cc[0]] + x0[cc[-1]]))
                    gy.append(error[j])
                    gc.append(colors[j])
                ax.plot(gx, gy, color=COLOR_CONNECTOR, lw=0.8, zorder=2)
                ax.scatter(gx, gy, **{'s': 8, 'c': gc, 'linewidths': 0, 'zorder': 3, **kwargs})
                if w > 1:
                    ax.text(0.99, 0.97, f'largest of every {w} checked intervals', transform=ax.transAxes,
                        ha='right', va='top', fontsize='x-small', color=COLOR_TEXT2)

        ax.axhline(1, color=COLOR_TEXT2, lw=1, ls='--', zorder=1)
        ax.set_yscale('log')
        ax.set_ylabel('Error / tolerance')
        self._finishAxes(ax, P)

        if show:
            plt.show(block=False)

        return ax


    def plotExtrapolation(self, ax=None, show=None, x='time', style=None, tmin=None, tmax=None,
                          unit=None, ncategories=8, multiple=False, legend=True, **kwargs):
        """
        Plot the extrapolation factor :math:`\\theta` of the kept solution in
        each extrapolated interval (see the ``accept`` option of the adaptive
        time stepper), coloured by the quantity whose element limited it.
        Light grey points are intervals where it was not limited
        (:math:`\\theta = 1`), and dark diamonds intervals where a model did
        not allow extrapolation (:math:`\\theta = 0`). See
        :py:meth:`plotTimeStep` for the parameters.

        :param kwargs: Passed on to ``matplotlib.axes.Axes.scatter``.

        :return: a matplotlib axis object.
        """
        from matplotlib.lines import Line2D

        P = kwargs.pop('_prepared', None) or self._prepare(x=x, style=style, tmin=tmin, tmax=tmax, unit=unit, ncategories=ncategories, multiple=multiple)

        if ax is None:
            ax = plt.axes()
            if show is None:
                show = True

        theta, names, x0 = P['theta'], P['thetaNames'], P['x0']
        ext = (theta >= 0)
        s = 14 if P['style'] == 'points' else 6

        handles = []
        free = ext & np.array([nm is None for nm in names], dtype=bool)
        model = ext & (names == 'model')
        limited = ext & ~free & ~model
        if np.any(free):
            ax.scatter(x0[free], theta[free], **{'s': s, 'color': COLOR_UNCHECKED, 'zorder': 2, 'linewidths': 0, **kwargs})
            handles.append(Line2D([], [], color=COLOR_UNCHECKED, marker='o', ls='none', ms=4, label='not limited'))

        cats = np.array([nm if nm in P['qcolor'] else 'other' for nm in names], dtype=object)
        for cat in P['top'] + ['other']:
            m = limited & (cats == cat)
            if not np.any(m):
                continue
            col = P['qcolor'].get(cat, COLOR_OTHER)
            mk  = P['qmarker'].get(cat, 'o') if P['style'] == 'points' else 'o'
            ax.scatter(x0[m], theta[m], **{'s': s, 'color': col, 'marker': mk, 'zorder': 3, 'linewidths': 0, **kwargs})
            handles.append(Line2D([], [], color=col, marker=mk, ls='none', ms=4, label=cat))

        if np.any(model):
            ax.scatter(x0[model], theta[model], s=20, marker='D', facecolors='none', edgecolors=COLOR_DARK, linewidths=1, zorder=4)
            handles.append(Line2D([], [], color=COLOR_DARK, marker='D', mfc='none', ls='none', ms=5, label='model'))

        ax.set_ylim(-0.05, 1.05)
        ax.set_ylabel(r'Extrapolation $\theta$')
        self._finishAxes(ax, P)

        if legend and len(handles) > 0:
            lkw = dict(handles=handles, frameon=False, fontsize='x-small', loc='lower left',
                bbox_to_anchor=(0, 1.0), ncol=min(len(handles), 6), handlelength=1.2,
                title='Limited by:', title_fontsize='x-small')
            try:
                ax.legend(alignment='left', **lkw)
            except TypeError:
                ax.legend(**lkw)

        if show:
            plt.show(block=False)

        return ax


    def plot(self, ax=None, show=None, x='time', style=None, tmin=None, tmax=None,
             unit=None, ncategories=8, multiple=False, extrapolation=None, **kwargs):
        """
        Plot an overview of the time steps: the time step of each interval
        coloured by the quantity with the largest error
        (:py:meth:`plotTimeStep`), for ``style='line'`` the rejected and
        failed intervals (:py:meth:`plotRejected`), the error relative to
        its tolerance (:py:meth:`plotError`) and, if the solution was
        extrapolated, the extrapolation factor (:py:meth:`plotExtrapolation`).
        See :py:meth:`plotTimeStep` for the parameters.

        :param ax:            List of matplotlib axes to plot in, one per
                              panel (time step, rejected intervals for
                              ``style='line'``, error, extrapolation factor).
                              Created in a new figure if not given.
        :param extrapolation: Whether to plot the extrapolation factor
                              (default: if any interval was extrapolated).
        :param kwargs:        Passed on to :py:meth:`plotTimeStep`.

        :return: a list of matplotlib axis objects.
        """
        P = self._prepare(x=x, style=style, tmin=tmin, tmax=tmax, unit=unit, ncategories=ncategories, multiple=multiple)

        if extrapolation is None:
            extrapolation = bool(np.any(P['theta'] >= 0))

        panels = ['dt'] + (['rejected'] if P['style'] == 'line' else []) + ['error'] + (['theta'] if extrapolation else [])
        heights = {'dt': 3, 'rejected': 0.35, 'error': 2, 'theta': 1.6}

        genax = ax is None
        if genax:
            hr = [heights[p] for p in panels]
            fig, ax = plt.subplots(len(panels), 1, sharex=True, figsize=(8, 1.6+0.9*sum(hr)),
                gridspec_kw={'height_ratios': hr})
            if show is None:
                show = True
        elif len(ax) != len(panels):
            raise ValueError(f"Expected {len(panels)} axes ({', '.join(panels)}), got {len(ax)}.")

        for a, p in zip(ax, panels):
            if p == 'dt':
                self.plotTimeStep(ax=a, show=False, _prepared=P, **kwargs)
            elif p == 'rejected':
                self.plotRejected(ax=a, show=False, _prepared=P)
            elif p == 'error':
                self.plotError(ax=a, show=False, _prepared=P)
            elif p == 'theta':
                self.plotExtrapolation(ax=a, show=False, _prepared=P)
            if a is not ax[-1]:
                a.set_xlabel('')

        if genax:
            fig.tight_layout()

        if show:
            plt.show(block=False)

        return ax
