# xmmlightcurve.py
#
# Written by: Ryan Tanner
# email: ryan.tanner@nasa.gov
#
# ESA (C) 2000-2026
# 
# This file is part of ESA's XMM-Newton Scientific Analysis System (SAS).
#
#    SAS is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#
#    SAS is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#    GNU General Public License for more details.
#
#    You should have received a copy of the GNU General Public License
#    along with SAS.  If not, see <http://www.gnu.org/licenses/>.
# 
# xmmlightcurve.py
# 
# Contains a class and methods for working with an XMM Light Curve.

# Standard library imports
import re, operator

# Third party imports
import matplotlib.pyplot as plt
import numpy as np
from numpy.typing import NDArray
from astropy.io import fits
from astropy.table import Table
from astropy.units import Quantity
from astropy import units as u

# Local application imports
from pysas.sasutils import (parse_value, 
                            set_unit,)
from pysas.logger import (_logger, 
                          _log_enable_terminal, 
                          _log_disable_terminal, 
                          _log_enable_file, 
                          _log_disable_file,)
from .xmmfiles import XMMFits

class XMMLightCurve:
    """
    A class to generate, store, and manipulate XMM-Newton X-ray light curves.

    A light curve object can either be created from a light curve file or from 
    an event list.

    To create an object from a file use the class method `lcurve_from_file`.

    To create an object from an event list use the function `create_light_curve` 
    that is found in the `XMMEventList` class.

    Either an array for `counts` or `rate` must be passed in. The corresponding 
    `counts` or `rate` array will be calculated using the array passed in along 
    with the `time` array.

    Parameters
    ----------
    time : list | NDArray | Quantity
        An array of time values.
    counts : list | NDArray | Quantity, optional
        An array of the number of counts per time bin, by default None
    rate : list | NDArray | Quantity, optional
        An array of the count rate per time bin, by default None
    err : list | NDArray | Quantity, optional
        Error for either the counts or rate arrays, by default None
    dt : int | float | Quantity, optional
        The size of the time bins, by default None
    gti : list | tuple, optional
        A Good Time Interval for the light curve, by default None
    err_dist : str, optional
        How the error distribution should be calculated if the error array was 
        not passed in, by default "poisson"
    instr : str, optional
        Which XMM instrument the data comes from, by default None

    Attributes
    ----------
    time : numpy.ndarray
        The array of time values.
    counts : numpy.ndarray
        The array of counts per time bin.
    rate : numpy.ndarray
        The array of counts per second per time bin.
    dt : float
        The size of the time bins.
    gti : list
        A Good Time Interval associated with this light curve.
    time_relative : numpy.ndarray
        The array of time values relative to the first or start time.

    Raises
    ------
    ValueError
        Either a counts or rate array must be passed in.
    ValueError
        Time resolution (dt) must be strictly positive.
    ValueError
        Time and counts arrays must be the same length.
    ValueError
        GTIs must be a list of tuples with start and stop times.
    KeyError
        Count column not found in FITS file.
    ValueError
        Could not find times in FITS file.
    ValueError
        new_dt must be greater than current dt.
    ValueError
        new_dt must be an exact multiple of current dt.
    """

    ###########################################################################
    # This class was created after looking at how other analysis codes 
    # handle light curves. Codes consulted include: SAS, Stingray, XGA, 
    # CIAO, HEASoft, and HENDRICS.
    # 
    # The outline of what was needed was turned into an AI prompt using 
    # ChatGSFC at NASA Goddard which created the basic structure of the 
    # class. The class was then extensively modified to handle all the 
    # instances where the AI had difficutly generating a solution.
    #
    
    def __init__(self,
                 time: list | NDArray | Quantity,
                 counts: list | NDArray | Quantity = None,
                 rate: list | NDArray | Quantity = None,
                 err: list | NDArray | Quantity = None,
                 dt: int | float | Quantity = None,
                 gti: list | tuple = None,
                 err_dist:str = "poisson",
                 instr: str = None,
                 **kwargs,
                ):
        """
        Initialisation method for creating an XMM light curve.        

        Raises
        ------
        ValueError
            Either a counts or rate array must be passed in.
        ValueError
            Time resolution (dt) must be strictly positive.
        ValueError
            Time and counts arrays must be the same length.
        ValueError
            GTIs must be a list of tuples with start and stop times.
        """
        
        self._xunit = u.second

        self._time = set_unit(time, self._xunit)

        if dt is None:
            dt = self._time[1] - self._time[0]

        self._dt = set_unit(dt, self._xunit)

        self._bin_lo = self._time[0]
        self._bin_hi = self._time[-1] + self._dt
        self._tstart = set_unit(kwargs.get('tstart', self._bin_lo), self._xunit)
        self._tstop  = set_unit(kwargs.get('tstop', self._bin_hi), self._xunit)

        ex_time = np.append(self._time.value,self._time[-1].value+self.dt)
        self._tmid = set_unit(0.5 * (ex_time[1:] + ex_time[:-1]), self._xunit)

        if counts is None and rate is None:
            raise ValueError('Either a counts or rate array must be passed in.')

        if rate is None:
            self._yunit = u.count
            self._counts = set_unit(counts, self._yunit)
            if err is not None:
                self._counts_err = set_unit(err, self._yunit)
            self._compute_from_counts()
        else:
            self._yunit = u.count / u.second
            self._rate = set_unit(rate, self._yunit)
            if err is not None:
                self._rate_err = set_unit(err, self._yunit)
            self._compute_from_rate()

        self.instrument = instr

        self._meanrate = None
        self._meancounts = None
        self._n = None
        
        if self.dt <= 0:
            raise ValueError("Time resolution (dt) must be strictly positive.")
        if len(self._time) != len(self._counts):
            raise ValueError("Time and counts arrays must be the same length.")

        if gti is None:
            # Default GTI covers the whole observation
            start = self._tstart
            stop  = self._tstop
            gti = [(start,stop)]
        else:
            if isinstance(gti, tuple):
                gti = [gti]
            if not isinstance(gti, list):
                raise ValueError("GTIs must be a list of tuples with start and stop times.")
            for sgti in gti:
                if len(sgti) != 2:
                    raise ValueError("GTIs must be a list of tuples with start and stop times.")

        self._gti = gti

        # GTI masking computation
        self._gti_mask = self._compute_gti_mask()

        data_header = kwargs.get('data_header', None)
        primary_header  = kwargs.get('primary_header', None)

        if data_header:
            self.data_header = data_header
        if primary_header:
            self.primary_header = primary_header
        
    # --- Properties (Read-only to prevent accidental corruption) ---
    @property
    def time(self):
        """The array of time values."""
        re_array = self._time[self._gti_mask]
        return re_array.value

    @property
    def counts(self):
        """The array of counts per time bin."""
        re_array = self._counts[self._gti_mask]
        return re_array.value

    @property
    def rate(self):
        """The array of counts per second per time bin."""
        re_array = self._rate[self._gti_mask]
        return re_array.value

    @property
    def dt(self):
        """The size of the time bins."""
        return self._dt.value

    @property
    def gti(self):
        """A Good Time Interval associated with this light curve."""
        return self._gti

    @property
    def time_relative(self):
        """The array of time values relative to the first or start time."""
        arr = (self._time - self._bin_lo)
        re_array = arr[self._gti_mask]
        return re_array.value
    
    # --- Math & Internal Methods ---
    
    def _compute_gti_mask(self):
        """
        Creates a boolean mask for time bins falling within GTIs.

        Input must be list of tuples: 
            [(start_1, stop_1), (start_2, stop_2), ...]

        NOTE: _compute_gti_mask as part of XMMLightCurve computes a mask of 
        **time bins** in the light curve. The similar function _compute_gti_mask
        that is part of XMMEventList computes a mask of **events** in the 
        event list.
        
        """
        mask = np.zeros_like(self._time.value, dtype=bool)
        for sgti in self._gti:
            start, stop = sgti
            # Check if the bin center falls within the GTI
            in_gti = (self._tmid.value >= parse_value(start,'s')) & (self._tmid.value <= parse_value(stop,'s'))
            mask |= in_gti
        return mask

    def _compute_from_counts(self):
        """
        Computes the rate array from the counts array.
        """
        self._rate = self._counts / self._dt
        # Add calc
        self._rate_err = None
        return

    def _compute_from_rate(self):
        """
        Computes the counts array from the rate array.
        """
        self._counts = self._rate * self._dt
        # Add calc
        self._counts_err = None
        return

    def _parse_expression(self, expression: str) -> dict:
        """Parses a filtering expression."""

        OPS = {'==': operator.eq, '!=': operator.ne,
               '<=': operator.le, '>=': operator.ge,
               '<':  operator.lt, '>':  operator.gt}
        expression = expression.strip()
        
        # Handle parentheses
        while expression.startswith('(') and expression.endswith(')'):
            depth = 0; is_matched = True
            for i, char in enumerate(expression):
                if char in '([': depth += 1
                elif char in ')]': depth -= 1
                if depth == 0 and i < len(expression) - 1:
                    is_matched = False; break
            if is_matched: expression = expression[1:-1].strip()
            else: break

        rel_pattern = rf"^\s*(RATE|COUNTS)?\s*(==|!=|<=|>=|<|>)\s*(.+)\s*$"
        m_rel = re.match(rel_pattern, expression, re.IGNORECASE)
        if m_rel:
            val = float(m_rel.group(3).strip())
            val = int(val) if val.is_integer() else val
            if not m_rel.group(1):
                keyword = 'RATE'
            else:
                keyword = m_rel.group(1).upper()
            return {'keyword'  : keyword,
                    'operator' : OPS[m_rel.group(2)],
                    'value'    : val,}
        else:
            raise ValueError(f'Filtering expression {expression} not recognized.')
    
    @classmethod
    def lcurve_from_file(cls,
                         fits_file: str,
                         timecolumn='TIME',
                         countcolumn='COUNTS',
                         datahdu=1,
                         **kwargs,
                        ):
        """
        A class method to create a light curve object from an XMM light curve 
        file.

        Parameters
        ----------
        fits_file : str
            The filename and path of the light curve file.
        timecolumn : str, optional
            The name of the column containing the time values, by default 'TIME'
        countcolumn : str, optional
            The name of the column containing the counts, by default 'COUNTS'
        datahdu : int, optional
            The number or name of the FITS data unit containing the light curve
            data, by default 1

        Returns
        -------
        XMMLightCurve
            An XMMLightCurve object from the file.

        Raises
        ------
        KeyError
            Count column not found in FITS file.
        ValueError
            Could not find times in FITS file.
        """
        lcfits = XMMFits(fits_file)
        data   = lcfits._data
        data_header    = lcfits.data_header
        primary_header = lcfits.primary_header
        if datahdu != 1:
            data = lcfits.get_data(ext=datahdu)
        table = Table(data)
        if countcolumn in table.colnames:
            counts = Quantity(table[countcolumn],u.count)
        elif 'RATE' in table.colnames:
            counts = Quantity(table['RATE'], u.count / u.second)
        else:
            raise KeyError(f'Count column {countcolumn} not found in {fits_file}.')
        # Check for NaNs
        if np.isnan(counts).any():
            good_mask = np.where(~np.isnan(counts))
        else:
            good_mask = np.arange(0, len(counts))
        # Apply mask
        counts = counts[good_mask]
        table  = table[good_mask]
        if timecolumn in table.colnames:
            time    = Quantity(table[timecolumn],'s')
            _dt     = lcfits.get_keyword('TIMEDEL', ext=1)
        else:
            t_start = lcfits.get_keyword('TSTART', ext=1)
            t_stop  = lcfits.get_keyword('TSTOP', ext=1)
            _dt     = lcfits.get_keyword('TIMEDEL', ext=1)
            if not all([t_start,t_stop,_dt]):
                raise ValueError(f'Could not find times in {fits_file}.')
            bins    = np.arange(t_start, t_stop + _dt, _dt)
            time    = Quantity(bins,'s')
        dt = Quantity(_dt,'s')

        if 'ERROR' in table.colnames:
            error = Quantity(table['ERROR'],counts.unit)
        else:
            error = Quantity([0]*len(counts),counts.unit)

        to_cls = {'time'  : time, 
                  'dt'    : dt, 
                  'err'   : error, 
                  'instr' : lcfits.instrument,
                  'tstart': lcfits.get_keyword('TSTART', ext=1),
                  'tstop' : lcfits.get_keyword('TSTOP', ext=1),
                  'data_header'    : data_header,
                  'primary_header' : primary_header,}
        
        if counts.unit == u.count:
            to_cls['counts'] = counts
        else:
            to_cls['rate']   = counts

        to_cls.update(kwargs)

        return cls(**to_cls)

    def rebin(self, new_dt: int | float):
        """
        Rebins the light curve to a new time resolution. new_dt must be an 
        integer multiple of the current dt.

        Parameters
        ----------
        new_dt : int | float
            The new time bin size.

        Returns
        -------
        XMMLightCurve
            A new XMMLightCurve object with the new time binning.

        Raises
        ------
        ValueError
            new_dt must be greater than current dt.
        ValueError
            new_dt must be an exact multiple of current dt.
        """
        if new_dt <= self._dt:
            raise ValueError("new_dt must be greater than current dt.")
            
        rebin_factor = new_dt / self._dt
        if not rebin_factor.is_integer():
            raise ValueError("new_dt must be an exact multiple of current dt.")
            
        factor = int(rebin_factor)
        
        # Truncate arrays to be divisible by the factor
        new_len = len(self._time) // factor * factor
        
        # Reshape and compute
        new_time = self._time[:new_len].reshape(-1, factor).mean(axis=1)
        new_counts = self._counts[:new_len].reshape(-1, factor).sum(axis=1)
        
        return XMMLightCurve(time=new_time, counts=new_counts, dt=new_dt, gti=self._gti)

    def plot(self,
             plot_rate=True,
             xmin=None,
             xmax=None,
             ymin=None,
             ymax=None,
             xscale='linear',
             yscale='linear',
             label=None,
             fontsize=18,
             lw=1.5,
             fig=None,
             ax=None,
             apply_mask=True,
             show_mask=False,
             relative_time=False,
             title=None,
             horizontal_lines=None,
             vertical_lines=None,
             **kwargs,):
        """
        Plots the lightcurve using Matplotlib.

        Parameters
        ----------
        plot_rate : bool, optional
            Whether to plot `counts` or `rate on the y-axis, by default True
        xmin : int | float, optional
            The x min limit, by default None
        xmax : int | float, optional
            The x max limit, by default None
        ymin : int | float, optional
            The y min limit, by default None
        ymax : int | float, optional
            The y max limit, by default None
        xscale : str, optional
            The scale to use on the x-axis, by default 'linear'
        yscale : str, optional
            The scale to use on the y-axis, by default 'linear'
        label : str, optional
            The label for the legend, by default None
        fontsize : int, optional
            The size of the font on the plot, by default 18
        lw : float, optional
            The plot line width, by default 1.5
        fig : matplotlib.figure.Figure, optional
            A matplotlib figure handle to use for the plot, by default None
        ax : matplotlib.axes.Axes, optional
            A matplotlib axis handle to use for the plot, by default None
        apply_mask : bool, optional
            Whether or not to apply a GTI mask, by default True
        show_mask : bool, optional
            Whether to plot the data filtered out by the GTI mask in green, by default False
        relative_time : bool, optional
            Whether to set the values on the x-axis relative to the start time, by default False
        title : str, optional
            The plot title, by default None
        horizontal_lines : int | float | list | tuple, optional
            Value(s) at which to draw horizontal line(s) on the plot, by default None
        vertical_lines : int | float | list | tuple, optional
            Value(s) at which to draw vertical line(s) on the plot, by default None

        Returns
        -------
        tuple
            The matplotlib figure and axes handles (fig, ax).
        """
        import matplotlib.pyplot as plt
        import numpy as np

        # Line colors
        color = kwargs.get('color', '#1f77b4')
        mask_color = kwargs.get('mask_color', '#76cd26')
        horz_color = kwargs.get('horz_color', 'red')
        vert_color = kwargs.get('vert_color', 'red')

        if fig is None:
            # Create Figure and Axes explicitly
            fig = plt.figure(figsize=(8, 5))
        if ax is not None:
            xscale = ax.get_xscale()
            yscale = ax.get_yscale()
        else:
            ax = fig.add_subplot(111)

        # Deal with time stuff
        if relative_time:
            x = self._time_relative.value
            if xmin is not None and xmin > self._tstart:
                xmin -= self._tstart
            if xmax is not None and xmax > self._tstart:
                xmax -= self._tstart
            if vertical_lines is not None:
                if isinstance(vertical_lines, (int, float)):
                    vertical_lines = [vertical_lines]
                for i,v_val in enumerate(vertical_lines):
                    if v_val > self._tstart:
                        vertical_lines[i] = v_val - self._tstart
        else:
            x = self._time.value
            if xmin is not None and xmin < self._tstart:
                xmin += self._tstart
            if xmax is not None and xmax < self._tstart:
                xmax += self._tstart
            if vertical_lines is not None:
                if isinstance(vertical_lines, (int, float)):
                    vertical_lines = [vertical_lines]
                for i,v_val in enumerate(vertical_lines):
                    if v_val < self._tstart:
                        vertical_lines[i] = v_val + self._tstart

        if plot_rate:
            raw_y = self._rate.value
            ylabel = f"Rate ({self._rate.unit})"
        else:
            raw_y = self._counts.value
            ylabel = f"Counts ({self._counts.unit})"
        
        # -------------------------------------------------------------
        # Handle GTI Masking and Plotting
        # -------------------------------------------------------------
        if label is None:
            label = f'dt = {self._dt}'
            
        if apply_mask:
            # y_good contains only the valid data
            y_good = np.where(self._gti_mask, raw_y, np.nan)
            ax.step(x, y_good, where='mid', color=color, linewidth=lw, label=label, zorder=3)
            
            if show_mask:
                # To connect the green line to the blue line, we must expand the 
                # "bad" mask by 1 index in both directions so they share a boundary point.
                bad_mask = ~self._gti_mask
                dilated_bad_mask = bad_mask.copy()
                
                # Shift mask left and right using array slicing to expand boundaries
                dilated_bad_mask[:-1] |= bad_mask[1:]  # Expand to the left
                dilated_bad_mask[1:]  |= bad_mask[:-1] # Expand to the right
                
                y_bad = np.where(dilated_bad_mask, raw_y, np.nan)
                
                ax.step(x, y_bad, where='mid', color=mask_color, linewidth=lw, label='Masked Data', alpha=0.7, zorder=2)
                
        else:
            # If masking is off, just plot all the raw data normally
            ax.step(x, raw_y, where='mid', color=color, linewidth=lw, label=label, zorder=3)
        
        # -------------------------------------------------------------
        # Draw Horizontal Lines
        # -------------------------------------------------------------
        if horizontal_lines is not None:
            if isinstance(horizontal_lines, (int, float)):
                horizontal_lines = [horizontal_lines]
            for h_val in horizontal_lines:
                ax.axhline(h_val, color=horz_color, linestyle='--', alpha=0.7, zorder=4)

        # -------------------------------------------------------------
        # Draw Vertical Lines
        # -------------------------------------------------------------
        if vertical_lines is not None:
            if isinstance(vertical_lines, (int, float)):
                vertical_lines = [vertical_lines]
            for v_val in vertical_lines:
                ax.axvline(v_val, color=vert_color, linestyle='--', alpha=0.7, zorder=4)
                
        # -------------------------------------------------------------
        # Axis Labeling and Styling
        # -------------------------------------------------------------
        ax.set_xlabel(f"Time ({self._time.unit})", fontsize=fontsize-2, fontweight='bold')
        ax.set_ylabel(ylabel, fontsize=fontsize-2, fontweight='bold')
        
        if title is None:
            if hasattr(self, 'instrument') and self.instrument is not None:
                title = f"XMM-Newton {self.instrument} Light Curve"
            else:
                title = "XMM-Newton Light Curve"
                
        ax.set_title(title, fontsize=fontsize, fontweight='bold')
        ax.set_xscale(xscale)
        ax.set_yscale(yscale)
        
        cxmin, cxmax = ax.get_xlim()
        cymin, cymax = ax.get_ylim()
        if xmin is None: xmin = cxmin
        if xmax is None: xmax = cxmax
        if ymin is None: ymin = cymin
        if ymax is None: ymax = cymax
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(ymin, ymax)
        
        # Tick parameters
        ax.minorticks_on()
        ax.tick_params(which='major', length=6, width=1.5, direction='in')
        ax.tick_params(which='minor', length=3, width=1, direction='in')
        ax.grid(True, linestyle=':', alpha=0.6, zorder=1)
        
        ax.legend()
        
        # Adjust layout tightly, standard in yt
        fig.tight_layout()
        
        return fig, ax

    def write_fits(self, filename):
        """Writes the light curve to a FITS file."""
        lc_table = Table([self._time, self._counts], names=('TIME', 'COUNTS'))
        lc_table.meta['DT'] = self._dt
        lc_table.write(filename, format='fits', overwrite=True)

    def filter_light_curve(self, 
                           filter: int|float|str, 
                           y_array: str = 'RATE',
                           **kwargs,):
        """
        Filters the light curve and creates a good time interval (GTI) based on 
        the filtering. If a number is passed in for the filter, it applies a 
        less than or equal to (<=) operator. Alternatively a filtering 
        expression can be passed in if a different operator (i.e. >, ==, !=) 
        is needed.

        Parameters
        ----------
        filter : int | float | str
            Value or expression.
        y_array : str, optional
            Which y array to use for filtering, 'RATE' or 'COUNTS', 
            by default 'RATE'.

        Examples
        ----------
        This creates a GTI where all RATE values are less than 8.5.
        >>>lc.filter_light_curve(8.5)

        This creates a GTI where all COUNTS values are less than 24.
        >>>lc.filter_light_curve(24,y_array='COUNTS')

        This creates a GTI where all RATE values are greater than or equal to 4.
        >>>lc.filter_light_curve('RATE >= 4')

        This creates a GTI where all COUNTS values are less than 18.
        >>>lc.filter_light_curve('COUNTS < 18')

        This creates a GTI where all RATE values are greater than 7.6.
        >>>lc.filter_light_curve('> 7.6')

        This creates a GTI where all RATE values are less than 7.6.
        >>>lc.filter_light_curve('< 7.6')
        """

        if isinstance(filter,(int,float)):
            filter = f'{y_array} <= {filter}'

        node = kwargs.get('node', None)

        if node is None:
            node = self._parse_expression(filter)

        keyword = node['keyword']
        op = node['operator']
        value = node['value']

        if keyword == 'RATE':
            mask = op(self.rate,value)
        else:
            mask = op(self.counts,value)
        
        time   = self.time
        tmax   = self._tstop.value

        gti = []
        tstart = None
        tend   = None
        for i, elem in enumerate(mask):
            if elem and not tstart:
                tstart = time[i]
            if not elem and tstart:
                tend = time[i]
            if tstart and i == (len(mask)-1):
                tend = tmax
            if tstart and tend:
                interval = (tstart,tend)
                gti.append(interval)
                tstart = None
                tend   = None

        self._gti = gti
        self._gti_mask = self._compute_gti_mask()






