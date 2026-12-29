# xmmfiles.py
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
# xmmfiles.py
# 
# Contains classes for different files used by SAS and pySAS.

# Standard library imports
import os, warnings, re, glob
import pathlib
from urllib.parse import urlparse
from pathlib import Path

# Third party imports
import numpy as np
from numpy.typing import NDArray
from astropy.io import fits
from astropy.table import QTable, Table
from astropy.units import Quantity
from astropy import units as u
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from astropy.utils.exceptions import AstropyWarning

# Local application imports
from pysas import sas_cfg
from pysas.sasutils import (parse_value, 
                            set_unit,
                            get_region,
                            path_and_filename,
                            parse_odf_filename,
                            parse_pps_filename)
from pysas.logger import (_logger, 
                          _log_enable_terminal, 
                          _log_disable_terminal, 
                          _log_enable_file, 
                          _log_disable_file,)

class _XMMFile:

    def __init__(self, 
                 filename: str = '', 
                 path: str     = '',
                 obsid: str    = '',
                 local: bool   = True,
                 odf: bool     = False,
                 pps: bool     = False,
                 ccf: bool     = False,
                 read_only: bool = True,
                 user_set: bool  = False,
                 environment_variable: str = '',
                ):

        # All attributes and methods start with _ to keep everything private.

        self._filename = filename
        self._path     = path
        self._namepath = os.path.join(self._path,self._filename)
        self._local    = local
        self._obsid    = obsid
        self._odf      = odf
        self._pps      = pps
        self._ccf      = ccf
        self._read_only = read_only
        self._user_set  = user_set
        self._environment_variable = environment_variable

        if not read_only and (self._odf or self._ccf):
            # Print warning about how these are protected files.
            pass

        if self._pps:
            self._pps_info = parse_pps_filename(self._namepath)
            self._obsid    = self._pps_info['obsid']

        if self._odf:
            self._odf_info = parse_odf_filename(self._namepath)
            self._obsid    = self._odf_info['OBS_ID']

        if not self._path and (self._pps or self._odf):
            data_dir = sas_cfg.get_setting('data_dir')
            obs_dir  = os.path.join(data_dir, self._obsid)
            files    = glob.glob(obs_dir+'/**/'+self._filename, recursive=True)
            if len(files) > 0:
                self._path, _ = path_and_filename(files[0])
                self._namepath = os.path.join(self._path,self._filename)
                self._local = True

        aw3_path_base = 's3://nasa-heasarc/xmm/data/rev0/'

        if self._odf:
            aw3_path = os.path.join(aw3_path_base,self._obsid,'ODF')
        elif self._pps:
            aw3_path = os.path.join(aw3_path_base,self._obsid,'PPS')
        elif self._ccf:
            # Add modified aw3_path_base later
            aw3_path = ''
            pass
        else:
            aw3_path = ''

        self._aw3_path = aw3_path

    def __repr__(self):
        return self._link
    
    @property
    def _link(self):
        if self._local:
            return os.path.join(self._path,self._filename)
        elif self._aw3_path:
            return os.path.join(self._aw3_path,self._filename)

    @classmethod
    def _get_xmm_file_object(cls, value, **kwargs):

        if not isinstance(value, (str, Path)):
            raise TypeError(f"Expected a str or pathlib.Path object, got {type(value).__name__}")
        
        to_cls = {}

        to_cls['path'], to_cls['filename'] = path_and_filename(value)

        # Check if local file
        to_cls['local'] = _XMMFile._is_local(to_cls['path'])

        # Check if filename matches ODF format.
        to_cls['odf'] = _XMMFile._is_odf_file(to_cls['filename'])

        # Check if filename matches PPS format.
        to_cls['pps'] = _XMMFile._is_pps_file(to_cls['filename'])

        to_cls.update(kwargs)

        return cls(**to_cls)
    
    def _set_environ_variable(self,
                              variable: str,
                              value: str | list = None,
                              prepend: bool = True,
                              force: bool = False):
        """
        The function first checks if the enviroment variable already exists. If not 
        it will be created and set to value. If variable alread exists the function 
        will check if value is already present. If not it will add it either 
        prepending (default) or appending. All this checking will be ignored if
        force = True.

        Parameters
        ----------
        variable : str
            The name of the environment variable to be set.
        value : str | list, optional
            The value to which the environment variable will be set, 
            by default None (self._link).
        prepend : bool, optional
            Whether to prepend or append the variable, by default True (prepend).
        force : bool, optional
            Whether to forcefully overwrite the pre-existing variable, 
            by default False.

        Raises
        ------
        TypeError
            Input value must be str or list.
        """

        self._environment_variable = variable

        if value is None:
            value = [self._link]

        if isinstance(value, str):
            value = [value]

        if not isinstance(value, list):
            raise TypeError('Input value must be str or list.')
        
        if force:
            os.environ[variable] = os.pathsep.join(value)
        else:
            for value in value:
                environ_var = os.environ.get(variable)
                # Create variable if it does not exist.
                if not environ_var:
                    os.environ[variable] = value
                else:
                    splitpath = environ_var.split(os.pathsep)
                    # Only add if the new value does not exist in the variable.
                    if not value in splitpath:
                        if prepend:
                            splitpath.insert(0,value)
                        else:
                            splitpath.append(value)
                        os.environ[variable] = os.pathsep.join(splitpath)

    def _make_dir(self, value = None):

        if value is None: value = self._link

        if isinstance(value, pathlib.PosixPath):
            value = str(value)
        try:
            if not os.path.isdir(value):
                os.makedirs(value, exist_ok=True)
                _logger.debug(f'Directory created: {value}')
        except Exception as e:
            raise ValueError(f"Cannot create directory: {e}") from e

        self._path  = value
        self._local = True

        return

    @staticmethod
    def _is_odf_file(filename):
        """
        Checks if a filename matches the ODF filename format:

            RRRR_obsidentif_IIUEEECCMMF.ZZZ

        Parameters
        ----------
        filename : str
            Must be a filename with no path.

        Returns
        -------
        bool
            Whether the filename matches the ODF filename format.
        """
        # Define the regex pattern for RRRR_obsidentif_IIUEEECCMMF.ZZZ
        # Breaking down the pattern:
        # RRRR (4) _ PPPPPPOOLL (10) _ II (2) U (1) EEE (3) CC (2) MM (2) F (1) \. ZZZ (3)
        pattern = r'^([A-Z0-9]{4})_([A-Z0-9]{10})_([A-Z0-9]{2})([A-Z0-9])([A-Z0-9]{3})([A-Z0-9]{2})([A-Z0-9]{2})([A-Z0-9])\.([A-Z0-9]{3})$'
        match = re.match(pattern, filename.upper())
        if match:
            return True
        else:
            return False

    @staticmethod
    def _is_pps_file(filename):
        """
        Checks if a filename matches the PPS filename format:

            POOOOOOOOOODDZEEETTTTTTSXXX.FFF

        Parameters
        ----------
        filename : str
            Must be a filename with no path.

        Returns
        -------
        bool
            Whether the filename matches the PPS filename format.
        """

        if len(filename) != 31:
            return False

        # Check if filename matches PPS format.
        pattern = r'^P(?:\d{10})(?:M1|M2|PN|EP|R1|R2|RG|OM|CA|OB)(?:S|U|X)(?:.{13})\.(?:FIT|FTZ|HTM|PNG|PDF|ASZ|ASC)$'
        match = re.match(pattern, filename)
        if match:
            return True
        else:
            return False

    @staticmethod
    def _is_local(path: str) -> bool:
        """
        Checks if a path is local.

        Parameters
        ----------
        path : str
            A path.

        Returns
        -------
        bool
            Whether the path is local.
        """
        parsed = urlparse(path)
        # If no scheme or scheme is 'file', it may be local
        if parsed.scheme in ('', 'file'):
            return os.path.exists(parsed.path)  # check if it exists on disk
        return False  # otherwise it's a remote URL

    @staticmethod
    def _is_path_to_AWS(path):
        """
        Checks if a path is an AWS HEASARC path.

        Parameters
        ----------
        path : str
            A path.

        Returns
        -------
        bool
            Whether the path is an AWS HEASARC path.
        """

        if 's3://nasa-heasarc/xmm/' in path:
            return True
        else:
            return False

class XMMFits:
    """
    A utility class for managing and extracting data from XMM-Newton FITS files.
    """
    
    def __init__(self, filename):

        self._xmmhdul = None

        if isinstance(filename, fits.hdu.hdulist.HDUList):
            self._xmmhdul = filename
            filename = filename.filename()
            
        file_obj = _XMMFile._get_xmm_file_object(filename)

        self._filename = file_obj._filename
        self._path     = file_obj._path
        self._namepath = file_obj._namepath
        self._local    = file_obj._local
        self._obsid    = file_obj._obsid
        self._aw3_path = file_obj._aw3_path

        if file_obj._pps:
            self._pps_info = file_obj._pps_info

        if file_obj._odf:
            self._odf_info = file_obj._odf_info

        if not self._local and not self._path:
            _logger.warning(f'The file {self._namepath} not found locally.')
            _logger.info(f'Will check if the file can be accessed through AWS.')
            if self._aw3_path:
                self._namepath = os.path.join(self._aw3_path,self._filename)

        try:
            if self._xmmhdul is None:
                self._xmmhdul = fits.open(self._namepath, 
                                          use_fsspec=True, 
                                          fsspec_kwargs={"anon": True})
        except Exception as e:
            raise ValueError(f"{self._filename} not recognized as a FITS file: {e}")

        self._telescope     = None
        self._instrument    = None
        self._exposure_time = None
        self._data          = None
            
        # Verify it's actually an XMM file upon initialization
        self._telescope = self.get_keyword('TELESCOP', ext=0)
        if self._telescope != 'XMM':
            _logger.warning(f"Warning: TELESCOP keyword is '{self._telescope}', expected 'XMM'.")
        
        self._primary_head  = self.get_header()
        self._instrument    = self.get_keyword('INSTRUME', ext=0)
        self._obsid        = self.get_keyword('OBS_ID', ext=0)
        keyword = 'ONTIME'
        if not self.has_keyword(keyword, ext=1): keyword = 'EXPOSURE'
        et = self.get_keyword(keyword, ext=1, default=0.0)
        self._exposure_time = set_unit(et,'s')
        ext = ''
        ext_names = ['EVENTS','RATE','COUNTS','SPECTRUM','SPECRESP',
                     'BADPIX','STDGTI','ATTHK','CALINDEX','MATRIX',
                     'EBOUNDS','SRCLIST',
                    ]
        for extnm in ext_names:
            if extnm in self._xmmhdul:
                ext = extnm
                break
        if ext:
            self._data      = self.get_data(ext=ext)
            self._data_head = self.get_header(ext=ext)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', AstropyWarning)
                if ext == 'EVENTS':
                    _wcs = WCS(self._data_head, keysel=['pixel'])
                    _wcs.pixel_shape = None
                    _wcs.pixel_bounds = None
                    self._wcs = _wcs.celestial
                    self._wcs.pixel_shape = (51840, 51840)
                else:
                    self._wcs = WCS(self._data_head)
        else:
            try:
                self._data = self.get_data(ext=0)
            except:
                self._data = None
            if self._data is not None:
                self._data_head = self.get_header(ext=0)
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore', AstropyWarning)
                    self._wcs   = WCS(self._data_head)
            else:
                self._data_head = None
                self._wcs = None

    # ---------------------------------------------------------
    # Properties (Quick access to common XMM metadata)
    # ---------------------------------------------------------
    @property
    def telescope(self):
        """For XMM files should be 'XMM'."""
        return self._telescope

    @property
    def instrument(self):
        """Returns the instrument name (e.g., EPN, EMOS1, EMOS2)."""
        return self._instrument

    @property
    def obsid(self):
        """Returns the Observation ID."""
        return self._obsid
        
    @property
    def exposure_time(self):
        """Returns the total exposure time in seconds."""
        return self._exposure_time.value

    @property
    def filename(self):
        """Returns the filename (and path if included)."""
        return self._namepath

    @property
    def _extension(self):
        """Returns the file extension."""
        _, extension = os.path.splitext(self._namepath)
        return extension

    @property
    def primary_header(self):
        return self._primary_head

    @property
    def data(self):
        return self._data

    @property
    def data_header(self):
        return self._data_head

    @property
    def wcs(self):
        return self._wcs

    @property
    def file_handle(self):
        self._xmmhdul = fits.open(self._namepath, 
                                  use_fsspec=True, 
                                  fsspec_kwargs={"anon": True})
        return self._xmmhdul

    @property
    def _link(self):
        if self._local:
            return os.path.join(self._path,self._filename)
        elif self._aw3_path:
            return os.path.join(self._aw3_path,self._filename)
    
    # ---------------------------------------------------------
    # Header Methods
    # ---------------------------------------------------------
    def has_keyword(self, keyword, ext=0):
        """
        Checks if a keyword exists in the header of a specific extension.
        'ext' can be an integer (0 for primary) or a string (e.g., 'EVENTS').
        """
        with fits.open(self._namepath,use_fsspec=True,fsspec_kwargs={"anon": True}) as hdul:
            try:
                header = hdul[ext].header
                return keyword in header
            except KeyError:
                _logger.error(f"Extension '{ext}' not found in the FITS file.")

    def get_keyword(self, keyword, ext=0, default=None):
        """
        Retrieves the value of a header keyword. 
        Returns 'default' if the keyword doesn't exist.
        """
        with fits.open(self._namepath,use_fsspec=True,fsspec_kwargs={"anon": True}) as hdul:
            try:
                header = hdul[ext].header
                return header.get(keyword, default)
            except KeyError:
                _logger.error(f"Extension '{ext}' not found in the FITS file.")

    def get_header(self, ext=0):
        """
        Returns the entire header for a given extension as an astropy Header object.
        """
        with fits.open(self._namepath,use_fsspec=True,fsspec_kwargs={"anon": True}) as hdul:
            return hdul[ext].header.copy()

    # ---------------------------------------------------------
    # Data Retrieval Methods
    # ---------------------------------------------------------

    def get_data(self, ext=1):
        """
        Extracts data by default from the first extension.
        """
        with fits.open(self._namepath,use_fsspec=True,fsspec_kwargs={"anon": True}) as hdul:
            data = hdul[ext].data
            if data is None:
                raise ValueError(f"No data found in extension {ext}.")
            # Return a copy so the array remains accessible after the file closes
            if isinstance(hdul[ext], fits.BinTableHDU):
                return Table(data.copy())
            else:
                return data.copy()

    def get_column(self, col_name, ext=1):
        """
        Shortcut to extract a single column of data (e.g., 'TIME', 'PI', 'RAWX') 
        as a numpy array.
        """
        with fits.open(self._namepath,use_fsspec=True,fsspec_kwargs={"anon": True}) as hdul:
            try:
                data = hdul[ext].data
                return np.array(data[col_name])
            except KeyError:
                _logger.error(f"Column '{col_name}' not found in extension '{ext}'.")

    # ---------------------------------------------------------
    # Utility Methods
    # ---------------------------------------------------------
    def info(self):
        """Prints a summary of the FITS file extensions and properties."""
        print(f"--- XMM FITS Info: {self._filename} ---")
        print(f"Instrument : {self.instrument}")
        print(f"Obs ID     : {self.obsid}")
        print("-" * 40)
        # astropy has a built-in info method that prints HDU structure
        with fits.open(self._namepath,use_fsspec=True,fsspec_kwargs={"anon": True}) as hdul:
            hdul.info()

    def _check_if_aws_s3(self,value):
        return 's3://nasa-heasarc/xmm/data/rev0/' in value[:32]


class XMMSourceList(XMMFits):

    def __init__(self,filename):
        super().__init__(filename)

        # Need to check if the source list is a PPS product or 
        # created by emldetect as they are different.

        self._PPS_file = False

        if 'SRC_NUM' in self.data.keys() and \
           'ORIGIN' in self.primary_header.keys():
            self._PPS_file = True
            self._read_sources_from_PPS_file()
        else:
            self._read_sources_from_emldetect_file()

    def _read_sources_from_PPS_file(self):

        SRC_NUM = self.data['SRC_NUM']
        RA      = set_unit(self.data['RA'],u.deg)
        DEC     = set_unit(self.data['DEC'],u.deg)
        RADIUS  = set_unit(np.full((len(SRC_NUM)), 30, dtype=np.float32),u.arcsec)

        self.sources = QTable([SRC_NUM,RA,DEC,RADIUS], names=('SRC_NUM','RA','DEC','RADIUS'))

    def _read_sources_from_emldetect_file(self):

        # Filter repeated data
        data = self.data[self.data['ID_BAND'] == 1]

        SRC_NUM = self.data['ML_ID_SRC']
        RA      = set_unit(self.data['RA'],u.deg)
        DEC     = set_unit(self.data['DEC'],u.deg)
        RADIUS  = set_unit(np.full((len(SRC_NUM)), 30, dtype=np.float32),u.arcsec)

        self.sources = QTable([SRC_NUM,RA,DEC,RADIUS], names=('SRC_NUM','RA','DEC','RADIUS'))

    def _get_regions(self):

        self._regions = {}

        for source in self.sources:
            region = get_region('CIRCLE',[source['RA'],source['DEC'],source['RADIUS']],False)
            self._regions[source['SRC_NUM']] = region



