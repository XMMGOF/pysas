# obsid.py
#
# Written by: Ryan Tanner
# email: ryan.tanner@nasa.gov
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
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
#    GNU General Public License for more details.
#
#    You should have received a copy of the GNU General Public License
#    along with SAS. If not, see <http://www.gnu.org/licenses/>.
# 
# obsid.py

# Standard library imports
import os, sys, shutil, glob, numbers, re, subprocess
from pathlib import Path
import requests
from bs4 import BeautifulSoup
from warnings import warn

# Third party imports
from astropy.io import fits

# Local application imports
from pysas import sas_cfg
from pysas.init_sas import _initializesas
from pysas.sastask import MyTask
from pysas.pysasplotutils import quick_image_plot as qip
from pysas.pysasplotutils import quick_light_curve_plot as qlcp
from pysas.xmmio.xmmfiles import _XMMFile
_gxfo = _XMMFile._get_xmm_file_object
from pysas.sasutils import download_data as dl_data
from pysas.sasutils import (parse_value, 
                            set_unit,
                            get_region,
                            path_and_filename,
                            load_json_from_package,)

from pysas.logger import (_logger, 
                          _log_enable_terminal, 
                          _log_disable_terminal, 
                          _log_enable_file, 
                          _log_disable_file,
                          _log_set_level,)

repo_opts = ['esa','xsa','heasarc','nasa','sciserver','fornax','aws']

class _ObsIDFiles:

    def __init__(self):

        self._file_dict = {'ODF' : [], 
                           'PPS' : [], 
                           'work' : [], 
                           'PNevt_list' : [], 
                           'M1evt_list' : [], 
                           'M2evt_list' : [], 
                           'R1evt_list' : [], 
                           'R2evt_list' : [], 
                           'R1spectra' : [], 
                           'R2spectra' : []}

    def __repr__(self):
        return self._file_dict
    
    @property
    def MOS1_Event_Lists(self):
        return self._file_dict['M1evt_list']

    @property
    def MOS2_Event_Lists(self):
        return self._file_dict['M2evt_list']

    @property
    def PN_Event_Lists(self):
        return self._file_dict['PNevt_list']

    @property
    def RGS1_Event_Lists(self):
        return self._file_dict['R1evt_list']

    @property
    def RGS2_Event_Lists(self):
        return self._file_dict['R2evt_list']

    @property
    def RGS1_Spectra(self):
        return self._file_dict['R1spectra']

    @property
    def RGS2_Spectra(self):
        return self._file_dict['R2spectra']

    @property
    def ODF(self):
        return self._file_dict['ODF']

    @property
    def PPS(self):
        return self._file_dict['PPS']

    @property
    def Work(self):
        return self._file_dict['work']

class _Base:

    def __init__(self, obsid, 
                 data_dir    = None,
                 logfilename = None,
                 tasklogdir  = None,
                 output_to_terminal = True,
                 output_to_file     = False):
        """
        Initialisation method for file handling super class. Checks for the 
        presence of data files for the obsid. Sets file links.
        """        
        if isinstance(obsid, numbers.Number):
            obsid = f'{obsid:010}'
        self._obsid       = obsid
        self._handle_logging(logfilename = logfilename,
                             tasklogdir  = tasklogdir,
                             output_to_terminal = output_to_terminal,
                             output_to_file     = output_to_file)
        
        # Creates the object self._data_dir
        self._config_data_dir(data_dir)

        # Creates the objects (but does not creat the directories!)
        #   self._obs_dir
        #   self._odf_dir
        #   self._pps_dir
        #   self._work_dir
        self._set_obs_sub_dirs()

        # Set up dummy variables
        self._ccf_cif = _gxfo('')
        self._sas_odf = _gxfo('')
        self._files = {}
        self._PPS_file_list = []

        # Check if things exist and set environment variables.
        self._set_obsid()

        # Set the download repository
        self._set_repo()

        # This simplifies discovery of several common PPS files.
        # Reasoning: While these files can be found using 
        # 'get_PPS_product_filenames', the returned list(s) 
        # would need additional filtering.
        # For example, 'EPIC_images' would take two calls to 
        # 'get_PPS_product_filenames' depending on whether the
        # Obs is slew or not. This gets around that.
        # Also, 'get_PPS_product_filenames' for SUMMAR files 
        # would return a list of multiple files. This allows the 
        # main file to be selected directly.
        self._file_patterns = {'main_summary'     : r'^.*OBX.*SUMMAR.*\.HTM$',
                               'RGS_event_lists'  : r'^.*(R1|R2).*EVENLI.*\.FTZ$',
                               'RGS_spectra'      : r'^.*(R1|R2).*RSPEC.*\.FTZ$',
                               'EPIC_event_lists' : r'^.*(M1|M2|PN).*EVLI.*\.FTZ$',
                               'EPIC_images'      : r'^.*(M1|M2|PN).*IMAGE_.*\.FTZ$'}

        products = load_json_from_package(os.path.join('_data','PPS_product_names.json'))

        self.PPS_Products = type('pps_products', (), {})()

        self.PPS_Products.EPIC = products['EPIC_products']
        self.PPS_Products.RGS  = products['RGS_products']
        self.PPS_Products.OBS  = products['Obs_products']
        self.PPS_Products.OM   = products['OM_products']

        _logger.debug('PPS product dicts loaded.')

    def _set_obsid(self):
        """
        --Not intended to be used by the end user. Internal use only.--

        Basic method for setting the environment variables for a single 'ObsID'.
        Checks for the existence of directories (data_dir, obs_dir, odf/pps, work).
        If critical directories are missing, it stops and returns.
        Sets up links to ccf.cif, SUM.SAS files, and event lists.
        """
        _logger.debug('Entered _set_obsid')

        # ---------------------------------------------------------
        # Validate Directories
        # ---------------------------------------------------------

        Exit = False
        has_odf  = os.path.exists(self.odf_dir)
        has_pps  = os.path.exists(self.pps_dir)
        has_work = os.path.exists(self.work_dir)

        if not os.path.exists(self.obs_dir):
            Exit = True
            _logger.info(f'obs_dir not found at {self.obs_dir}. User must download data!')
            _logger.debug('Exiting _set_obsid, obs_dir does not exist.')

        if not Exit and not (has_odf or has_pps):
            Exit = True
            _logger.info('Neither ODF nor PPS directories found! User must download data!')
            _logger.debug('Exiting _set_obsid, neither odf_dir nor pps_dir directories exist.')

        if Exit:
            if 'SAS_ODF' in os.environ:
                self._sas_odf = _gxfo('')
                _logger.debug('Clearing previously set environment variable "SAS_ODF".')
                del os.environ['SAS_ODF']
            if 'SAS_CCF' in os.environ:
                self._ccf_cif = _gxfo('')
                _logger.debug('Clearing previously set environment variable "SAS_CCF".')
                del os.environ['SAS_CCF']
            return
            
        if not has_work:
            _logger.info(f'Work directory not found. Will be created later.')
        
        # ---------------------------------------------------------
        # Populate File Lists and Initial SAS_ODF
        # ---------------------------------------------------------
        if has_odf:
            _logger.info(f'odf_dir found at {self.odf_dir}.')
            self._sas_odf._set_environ_variable('SAS_ODF', value = self.odf_dir, force = True)
            self._files['ODF'] = self._get_list_of_ODF_files()
            
        if has_pps:
            _logger.info(f'pps_dir found at {self.pps_dir}.')
            self._files['PPS'] = self._get_list_of_PPS_files()

        if has_work:
            _logger.info(f'work_dir found at {self.work_dir}.')
            self._files['work'] = self._get_list_of_work_files()

        # ---------------------------------------------------------
        # Search for Calibration and Summary Files
        # ---------------------------------------------------------
        _logger.info(f'Searching {self.obs_dir} for ccf.cif and *SUM.SAS files...')

        # Find and set CCF
        if self._check_for_ccf_cif():
            _logger.info(f"SAS_CCF = {self.ccf_cif}")

        # Find and set SUM.SAS (Overwrites SAS_ODF if found)
        if self._check_for_SUM_SAS():
            _logger.info(f"SAS_ODF = {self.sas_odf}")

        # ---------------------------------------------------------
        # Check for Event Lists and Spectra
        # ---------------------------------------------------------
        self._find_event_list_files(print_output=self._output_to_terminal)
        self._find_rgs_spectra_files(print_output=self._output_to_terminal)

        # ---------------------------------------------------------
        # Finalize
        # ---------------------------------------------------------
        if has_work:
            os.chdir(self.work_dir)
            _logger.info(f'Changed to work_dir: {self.work_dir}')
        _logger.debug('Exiting _set_obsid, success!')

        return
    
    @property
    def obsid(self):
        """The 10 digit Observation ID."""
        return self._obsid

    def _get_data_dir(self):
        return self._data_dir._link
    def _set_data_dir(self, value):
        self._data_dir._make_dir(value)
        self._set_obs_sub_dirs()
        self._set_obsid()
        self._data_dir._user_set = True
    data_dir = property(_get_data_dir, _set_data_dir,
                doc="""Path to the base data directory.""")

    def _get_obs_dir(self):
        return self._obs_dir._link
    def _set_obs_dir(self, value):
        self._obs_dir._make_dir(value)
        self._set_obs_sub_dirs(set_obs_dir=False)
        self._set_obsid()
        self._obs_dir._user_set = True
    obs_dir = property(_get_obs_dir, _set_obs_dir,
                       doc="""Path to the observation data directory,
                       by default 'data_dir/obsid'.""")

    def _get_odf_dir(self):
        return self._odf_dir._link
    def _set_odf_dir(self, value):
        path, filename = path_and_filename(value)
        self._odf_dir._filename = filename
        self._odf_dir._path     = path
        if not filename:
            self._odf_dir._make_dir()
        self._odf_dir._user_set = True
    odf_dir = property(_get_odf_dir, _set_odf_dir,
                doc="""Path to the directory containing the ODF data products,
                by default 'obs_dir/ODF'.""")

    def _get_pps_dir(self):
        return self._pps_dir._link
    def _set_pps_dir(self, value):
        path, filename = path_and_filename(value)
        self._pps_dir._filename = filename
        self._pps_dir._path     = path
        self._pps_dir._make_dir()
        self._pps_dir._user_set = True
    pps_dir = property(_get_pps_dir, _set_pps_dir,
                doc="""Path to the directory containing the PPS data products,
                by default 'obs_dir/PPS'.""")

    def _get_work_dir(self):
        return self._work_dir._link
    def _set_work_dir(self, value):
        path, filename = path_and_filename(value)
        self._work_dir._filename = filename
        self._work_dir._path     = path
        self._work_dir._make_dir()
        self._work_dir._user_set = True
    work_dir = property(_get_work_dir, _set_work_dir,
                doc="""Path to the directory containing the SAS generated data 
                products, by default 'obs_dir/work'.""")
    
    def _get_sas_odf(self):
        return self._sas_odf._link
    def _set_sas_odf(self, value):
        path, filename = path_and_filename(value)
        self._sas_odf._filename = filename
        self._sas_odf._path     = path
        if not filename:
            self._sas_odf._make_dir()
        self._sas_odf._set_environ_variable('SAS_ODF', force = True)
        self._sas_odf._user_set = True
    sas_odf = property(_get_sas_odf, _set_sas_odf,
                doc="""Path to the *SUM.SAS file or the odf_dir.""")
    
    def _get_ccf_cif(self):
        return self._ccf_cif._link
    def _set_ccf_cif(self, value):
        path, filename = path_and_filename(value)
        self._ccf_cif._filename = filename
        self._ccf_cif._path     = path
        self._ccf_cif._set_environ_variable('SAS_CCF', force = True)
        self._ccf_cif._user_set = True
    ccf_cif = property(_get_ccf_cif, _set_ccf_cif,
              doc="""Path to the calibration index file.""")

    def get_PPS_product_filenames(self,
                                  pattern_dict: dict, 
                                  list_of_files: list | None = None):
        """
        Returns a list of PPS filenames based on a filename pattern dictionary.

        The dictionary passed in must have the keys:

            'Source' : Data source identifier (DD)

            'Product': Product filename field (TTTTTT)

            'Format' : File format or extension (FFF)

        This follows the general format for PPS file names:

            POOOOOOOOOODDUEEETTTTTTSXXX.FFF

        Parameters
        ----------
        pattern_dict : dict
            PPS product type pattern dictionary.
        list_of_files : list | None, optional
            List of files to search, by default will use self.files['PPS'].

        Returns
        -------
        list
            List of PPS files matching the product type pattern dictionary.
        """

        source  = pattern_dict['Source']
        product = pattern_dict['Product']
        format  = pattern_dict['Format']

        pattern = f'.*{source}.*{product}.*{format}'

        files = self.get_PPS_filenames_with_pattern(pattern, list_of_files=list_of_files)

        return files

    def get_PPS_filenames_with_pattern(self, 
                                       pattern: str, 
                                       list_of_files: list | None = None):
        """
        Returns a list of PPS filenames based on the regular expression pattern 
        passed in.

        Parameters
        ----------
        pattern : str
            A string with a regular expression (re) pattern. The pattern must 
            use proper 're' operators for the 're' python package.
        list_of_files : list | None, optional
            A list of filenames to search, by default will use 
            self.files['PPS'].

        Returns
        -------
        list
            List of files matching the pattern passed in.
        """

        _logger.debug(f'Searching PPS files for pattern: {pattern}')

        # -------------------------------------------------------------
        # Priority: List of files passed in -> Stored PPS list of files
        # -------------------------------------------------------------
        files_to_search = list_of_files or self._PPS_file_list

        # -------------------------------------------------------------
        # Fallback: Get the list of all PPS files
        # -------------------------------------------------------------
        if not files_to_search:
            # Store the list of PPS filenames
            self._PPS_file_list = self._get_list_of_PPS_files()
            files_to_search     = self._PPS_file_list

        files = []
        for filename in files_to_search:
            if re.search(pattern,filename):
                files.append(filename)

        _logger.debug(f'Number of files found: {len(files)}')
        
        return files
    
    def _get_all_PPS_filenames(self):
        """
        This returns a list of all possible PPS filenames, regardless of
        whether or not the PPS files have already been downloaded.

        Returns
        -------
        list
            List of all PPS files for the Obs ID.
        """
        reqs = requests.get(f'https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/{self._obsid}/PPS/')
        soup = BeautifulSoup(reqs.text, 'html.parser')

        self._PPS_file_list = []
        for link in soup.find_all('a'):
            file = link.get('href')
            if file[0] == 'P':
                self._PPS_file_list.append(file)

        _logger.debug(f'{len(self._PPS_file_list)} files found.')

        return
    
    def _find_event_list_files(self, print_output: bool = True):
        """
        Checks the observation directory (obs_dir) for basic unfiltered 
        event list files created by 'epproc', 'emproc', 'epchain', 
        'emchain', and 'rgsproc'.

        Adds them to 'files' dictrionary with the keys:

            'PNevt_list'
            'M1evt_list'
            'M2evt_list'
            'R1evt_list'
            'R2evt_list'

        Parameters
        ----------
        print_output : bool, optional
            Print list of files found, by default True
        """
        
        _logger.debug('Entering _find_event_list_files')

        file_keys = ['PNevt_list','M1evt_list','M2evt_list','R1evt_list','R2evt_list']
        inst_list = ['EPN','EMOS1','EMOS2','RGS1','RGS2']
        for key in file_keys: self._files[key] = []

        event_lists = glob.glob(self.obs_dir+'/**/*Evts.ds', recursive=True) + \
                      glob.glob(self.obs_dir+'/**/*EVLI*', recursive=True)   + \
                      glob.glob(self.obs_dir+'/**/*EVENLI*', recursive=True)

        for filename in event_lists:
            file = os.path.abspath(filename)
            if re.search('(.*EPN.*Evts.ds$|.*PN.*EVLI.*.(FIT|FTZ)$)',file):
                self._files['PNevt_list'].append(file)
                _logger.debug(f'EPN event list found: {file}')

            if re.search('(.*EMOS1.*Evts.ds$|.*M1.*EVLI.*.(FIT|FTZ)$)',file):
                self._files['M1evt_list'].append(file)
                _logger.debug(f'EMOS1 event list found: {file}')

            if re.search('(.*EMOS2.*Evts.ds$|.*M2.*EVLI.*.(FIT|FTZ)$)',file):
                self._files['M2evt_list'].append(file)
                _logger.debug(f'EMOS2 event list found: {file}')

            if re.search('.*R1.*EVENLI.*.(FIT|FTZ)$',filename):
                self._files['R1evt_list'].append(file)
                _logger.debug(f'RGS1 event list found: {file}')

            if re.search('.*R2.*EVENLI.*.(FIT|FTZ)$',filename):
                self._files['R2evt_list'].append(file)
                _logger.debug(f'RGS1 event list found: {file}')

        for i, key in enumerate(file_keys):
            if len(self._files[key]) > 0:
                self._files[key].sort()
                if print_output:
                    print(" > {0} {1} event list(s) found.\n".format(len(self._files[key]),inst_list[i]))
                    for x in self._files[key]:
                        print("    " + x + "\n")
            else:
                _logger.debug(f'No event lists for {inst_list[i]} found.')

        
        _logger.debug('Exiting _find_event_list_files')
        return
    
    def _find_rgs_spectra_files(self, print_output: bool = True):
        """
        Check for RGS spectra files created by rgsproc. Adds them to 
        'files' dictrionary with the keys:

            'R1SPEC'
            'R2SPEC'

        Parameters
        ----------
        print_output : bool, optional
            Print list of files found, by default True
        """
        _logger.debug('Entering _find_rgs_spectra_files')

        file_keys = ['R1spectra','R2spectra']
        inst_list = ['RGS1','RGS2']
        for key in file_keys: self._files[key] = []

        spectra = glob.glob(self.obs_dir+'/**/*RSPEC*', recursive=True)

        for filename in spectra:
            file = os.path.abspath(filename)
            if re.search('.*R1.*RSPEC.*.(FIT|FTZ)$',file):
                self._files['R1spectra'].append(file)
                _logger.debug(f'RGS1 spectrum found: {file}')

            if re.search('.*R2.*RSPEC.*.(FIT|FTZ)$',file):
                self._files['R2spectra'].append(file)
                _logger.debug(f'RGS2 spectrum found: {file}')

        for i, key in enumerate(file_keys):
            if len(self._files[key]) > 0:
                self._files[key].sort()
                if print_output:
                    print(" > {0} {1} spectra found.\n".format(len(self._files[key]),inst_list[i]))
                    for x in self._files[key]:
                        print("    " + x + "\n")
            else:
                _logger.debug(f'No RGS spectra for {inst_list[i]} found.')

        _logger.debug('Exiting _find_rgs_spectra_files')
        return
    
    def _check_for_ccf_cif(self) -> bool:
        """
        Checks for the calibration index file (ccf.cif). If it exists, 
        inserts file name in self.ccf_cif.

        Returns
        -------
        bool
            Whether or not the file was found.
        """

        # Looking for calibration index file (ccf.cif or CALIND).
        ccf_cif_file = None
        ccfcif_list = glob.glob(self.obs_dir+'/**/*ccf.cif', recursive=True)
        if len(ccfcif_list) > 0:
            _logger.info(f'Found ccf.cif file in {ccfcif_list[0]}.')
            ccf_cif_file = ccfcif_list[0]
        else:
            _logger.debug('No ccf.cif file found. Searching for CALIND file.')
            calind_list = glob.glob(self.obs_dir+'/**/*OBX*CALIND*.FTZ', recursive=True)
            if len(calind_list) > 0:
                _logger.info(f'Found CALIND file in {calind_list[0]}.')
                ccf_cif_file = calind_list[0]
            else:
                _logger.info('Neither ccf.cif nor CALIND files found!')

        if ccf_cif_file:
            path, filename = path_and_filename(ccf_cif_file)
            self._ccf_cif._filename = filename
            self._ccf_cif._path     = path
            self._ccf_cif._local    = True
            self._ccf_cif._set_environ_variable('SAS_CCF', force = True)
            return True
        else:
            return False
    
    def _check_for_SUM_SAS(self) -> bool:
        """
        Checks for the *SUM.SAS file. If it exists, inserts file name in 
        self.sas_odf.

        Returns
        -------
        bool
            Returns True if the *SUM.SAS file is found.
        """

        Exists = False

        _logger.debug('Searching for *SUM.SAS file.')
        sum_sas_file = glob.glob(self.obs_dir+'/**/*SUM.SAS', recursive=True)
        if sum_sas_file:
            sum_sas_file = sum_sas_file[0]
            _logger.info(f'{sum_sas_file} is present.')
            Exists = True
            # Check that the SUM.SAS file PATH keyword points to a real ODF directory
            with open(sum_sas_file) as inf:
                lines = inf.readlines()
                for line in lines:
                    if 'PATH' in line:
                        key, path = line.split()
                        if not os.path.exists(path):
                            _logger.error(f'Summary file PATH {path} does not exist. Rerun basic_setup with overwrite=True.')
                            print(f'\nSummary file PATH {path} does not exist. \n\n>>>>Rerun basic_setup with overwrite=True.')
                            Exists = False
                        MANIFEST = glob.glob(os.path.join(path, 'MANIFEST*'))
                        if len(MANIFEST) == 0:
                            _logger.error(f'Missing MANIFEST file in {path}. Missing ODF components? Rerun basic_setup with overwrite=True.')
                            print(f'\nMissing MANIFEST file in {path}. Missing ODF components? \n\n>>>>Rerun basic_setup with overwrite=True.')
                            Exists = False
        else:
            _logger.info('*SUM.SAS file not found.')
        
        if Exists:
            path, filename = path_and_filename(sum_sas_file)
            self._sas_odf._filename = filename
            self._sas_odf._path     = path
            self._sas_odf._local    = True
            self._sas_odf._set_environ_variable('SAS_ODF', force = True)
            return True
        else:
            return False
    
    def _config_data_dir(self, data_dir = None):
        """
        Sets the data_dir using the following hierarchy:
            1. data_dir passed into this function
            2. self.data_dir: previously validated data_dir
            2. data_dir from config file
            3. cwd

        If data_dir does not exist then it will be created.

        Parameters
        ----------
        data_dir : str
            Sets the data directory.
        """
        _logger.debug('Entered _config_data_dir')

        if hasattr(self, '_data_dir'): 
            curr_data_dir = self.data_dir
        else:
            curr_data_dir = None

        # ---------------------------------------------------------
        # 1 & 2. Priority: Function argument -> Instance attribute
        # ---------------------------------------------------------
        target_dir = data_dir or curr_data_dir

        # ---------------------------------------------------------
        # 3 & 4. Fallback: Config file -> Current Working Directory
        # ---------------------------------------------------------
        if not target_dir:
            # Check config file safely
            config_dir = None
            if sas_cfg.config.has_option('sas', 'data_dir'):
                config_dir = sas_cfg.get_setting('data_dir')

            # Use config_dir if it exists, otherwise fallback to CWD
            if config_dir and os.path.exists(config_dir):
                target_dir = config_dir
                _logger.info(f'Using data_dir from config file: {config_dir}')
            else:
                target_dir = os.getcwd()
                _logger.info(f'Using current directory for data_dir: {target_dir}')
        else:
            _logger.info(f'Setting data_dir to user input: {target_dir}')

        # ---------------------------------------------------------
        # Path Resolution and Directory Creation
        # ---------------------------------------------------------
        self._data_dir = _gxfo(os.path.abspath(target_dir))

        # Safely create the directory (and any necessary parent directories)
        if not os.path.isdir(self.data_dir):
            _logger.info(f'{self.data_dir} does not exist. Creating it!')
            self._data_dir._make_dir()

        _logger.info(f'Data directory = {self.data_dir}')
        _logger.debug('Exiting _config_data_dir')

        return
    
    def _set_obs_sub_dirs(self, set_obs_dir = True):
        """
        Sets obs_dir, odf_dir, pps_dir, and work_dir. 
        """

        if set_obs_dir:
            self._obs_dir  = _gxfo(os.path.join(self.data_dir, self._obsid))
            _logger.debug(f'Observation directory set: {self.obs_dir}')

        self._odf_dir  = _gxfo(os.path.join(self.obs_dir, 'ODF'))
        self._pps_dir  = _gxfo(os.path.join(self.obs_dir, 'PPS'))

        work_dir_name = sas_cfg.get_setting('work_dir_name')
        self._work_dir = _gxfo(os.path.join(self.obs_dir, work_dir_name))

        _logger.debug(f'ODF directory set: {self.odf_dir}')
        _logger.debug(f'PPS directory set: {self.pps_dir}')
        _logger.debug(f'Work directory set: {self.work_dir}')

        return

    def _create_obs_sub_dirs(self):
        """
        Creates the obs_dir, odf_dir, pps_dir, and work_dir. 
        """

        self._obs_dir._make_dir()
        self._odf_dir._make_dir()
        self._pps_dir._make_dir()
        self._work_dir._make_dir()

        return

    def _handle_logging(self,
                        data_dir    = None,
                        logfilename = None,
                        tasklogdir  = None,
                        output_to_terminal = True,
                        output_to_file     = False):

        pysas_verbosity = sas_cfg.get_setting('pysas_verbosity')
        if output_to_terminal:
            _log_enable_terminal(level=pysas_verbosity)
        else:
            _log_disable_terminal()
        self._output_to_terminal = output_to_terminal
        if output_to_file:
            # Set the directory for log files.
            # Log directory will be (in this order):
            # 1. Directory passed in by the user
            # 2. data_dir
            # 3. cwd
            if tasklogdir is not None:
                if not os.path.exists(tasklogdir):
                    _logger.warning(f'Warning: User defined tasklogdir, {tasklogdir} does not exist!')
                    _logger.warning(f'Resetting tasklogdir to the current directory!')
                    tasklogdir = Path.cwd()
            else:
                if data_dir is not None and os.path.exists(data_dir):
                    tasklogdir = data_dir
                else:
                    tasklogdir = Path.cwd()
            if logfilename is None:
                logfilename = 'ObsID_' + self._obsid + '.log'
            _log_enable_file(os.path.join(tasklogdir,logfilename), level=pysas_verbosity)
        else:
            _log_disable_file()
        self._logfilename = logfilename
        self._tasklogdir = tasklogdir
        self._output_to_file = output_to_file

    def _set_repo(self, repo = None):
        """
        Validates the download repository to use. If repo is 'None' then pysas 
        will use the repo value from the config file.
        
        Options include: 

        'esa','xsa','heasarc','nasa','sciserver','fornax','aws'

        Parameters
        ----------
        repo : str, optional
            The repo to use for downloading files, by default None.

        Raises
        ------
        ValueError
            Download repository not recognized.
        """

        if hasattr(self, 'repo'): 
            curr_repo = self.repo
        else:
            curr_repo = None

        target_repo = repo or curr_repo

        # Set repo from config file (default 'esa')
        _logger.debug(f'Checking repo: {repo}')
        if not target_repo:
            self.repo = sas_cfg.get_setting('repo')
            _logger.debug(f'repo from config: {repo}')
            return
        else:
            self.repo = target_repo
            if self.repo.lower() not in repo_opts:
                _logger.error('Download repository not recognized!')
                raise ValueError(f'Download repository {self.repo} not recognized. '\
                                 f'Allowed Options for repo are {repo_opts}.')
            else:
                _logger.info(f'Will download data from {self.repo}.')
            return
    
    def _check_for_manifest(self,return_file_name: bool = False):
        """
        Checks if manifest file exists.

        Parameters
        ----------
        return_file_name : bool, optional
            Whether or not to return the name of the MANIFEST file.
        
        Returns
        -------
        str
            Name of the MANIFEST file.
        """

        exists = False

        MANIFEST = glob.glob(self.obs_dir+'/**/*MANIFEST*', recursive=True)
        if len(MANIFEST) > 0:
            if os.path.exists(MANIFEST[0]): 
                exists = True
                MANIFEST = MANIFEST[0]
        
        if return_file_name:
            return exists, MANIFEST
        else:
            return exists
    
    def _get_list_of_ODF_files(self):
        """
        Returns list of all files in the the ODF directory.

        Returns
        -------
        list
            List of all files in the odf_dir.
        """
        file_list = []
        if os.path.exists(self.odf_dir):
            file_list = glob.glob(self.odf_dir+'/*')

        return file_list
    
    def _get_list_of_PPS_files(self):
        """
        Returns list of all files in the the PPS directory.

        Returns
        -------
        list
            List of all files in the pps_dir.
        """
        file_list = []
        if os.path.exists(self.pps_dir):
            file_list = glob.glob(self.pps_dir+'/*')
        
        # Remove 'index.html' from the list if present.
        try:
            file_list.remove(os.path.join(self.pps_dir,'index.html'))
        except ValueError:
            pass

        return file_list
    
    def _get_list_of_work_files(self):
        """
        Returns list of all files in the the work directory.

        Returns
        -------
        list
            List of all files in the work_dir.
        """
        file_list = []
        if os.path.exists(self.work_dir):
            file_list = glob.glob(self.work_dir+'/*')

        return file_list
    
    def _inisas(self,sas_dir,sas_ccfpath,verbosity=4,suppress_warning=1):
        """
        --Not intended to be used by the end user. Internal use only.--

        Simple wrapper for '_initializesas' defined in init_sas.py.

        SAS initialization should happen automatically.

        Parameters
        ----------
        sas_dir : str
            Path to SAS directory.
        sas_ccfpath : str
            Path to SAS calibration directory.
        verbosity : int
            SAS verbosity value. Defaults to 4.
        suppress_warning : int
            SAS suppress warning value. Defaults to 1.
        """
        self.sas_dir = sas_dir
        self.sas_ccfpath = sas_ccfpath
        self.verbosity = verbosity
        self.suppress_warning = suppress_warning

        return_info = _initializesas(self.sas_dir, self.sas_ccfpath, 
                                    verbosity = self.verbosity, 
                                    suppress_warning = self.suppress_warning)
        print(return_info)
        return

    def _sas_talk(self,verbosity=4,suppress_warning=1):
        """
        Simple function to set general SAS veriables 'verbosity' and 
        'suppress_warning'.

        Parameters
        ----------
        verbosity : int
            SAS verbosity value. Defaults to 4.
        suppress_warning : int
            SAS suppress warning value. Defaults to 1.
        """

        self.verbosity = verbosity
        self.suppress_warning = suppress_warning

        os.environ['SAS_VERBOSITY'] = '{}'.format(self.verbosity)
        os.environ['SAS_SUPPRESS_WARNING'] = '{}'.format(self.suppress_warning)
    
    def _remove_attr(self, attr_name):
        """
        Removes an attribute from 'self'.

        Parameters
        ----------
        attr_name : str
            Name of attribute to remove from 'self'.
        """
        if hasattr(self, attr_name): delattr(self, attr_name)

class ObsID(_Base):
    """
    Class for handling XMM data files for a single Observation ID (Obs ID).

    Parameters
    ----------
    obsid : str or int
        The 10 digit Observation ID.
    data_dir : str, optional
        Data directory. Defaults to the current directory or set by 
        sas_config file.

    Attributes
    ----------
    obsid : str
        The Obs ID for the current data.
    data_dir : str
        The top level directory for data from multiple Obs IDs.
    obs_dir : str
        The top level directory for data for a single Obs ID. By default, 
        obs_dir = data_dir/obsid
    odf_dir : str
        The directory containing the ODF files for a single Obs ID. By default,
        odf_dir = obs_dir/ODF
    pps_dir : str
        The directory containing the PPS files for a single Obs ID. By default,
        pps_dir = obs_dir/PPS
    work_dir : str
        The directory containing the files generated by running SAS tasks on a 
        single Obs ID. By default, work_dir = obs_dir/work
    sas_odf : str
        The path to the *SUM.SAS file created by running 'odfingest' on the ODF 
        files for a single Obs ID. By default is located in the work_dir.
    ccf_cif : str
        The path to the calibration index file (ccf.cif) created by running 
        'cifbuild' for a single Obs ID. By default is located in the work_dir.
    
    Other Parameters
    ----------------
    logfilename : str, optional
        Name of log file where all output will be written. Overrides 
        default log file names. Defaults to either {obsid}.log or 
        {taskname}.log.
    tasklogdir : str, optional
        Directory for log files. Overrides default log directory. Defaults 
        to work_dir.
    output_to_terminal : bool, optional
        Whether to print log output to the terminal.
        Defaults to True.
    output_to_file : bool, optional
        Whether to write log output to a file.
        Defaults to False.
    """
    def __init__(self, obsid, 
                 data_dir    = None,
                 logfilename = None,
                 tasklogdir  = None,
                 output_to_terminal = True,
                 output_to_file     = False):
        """
        Initialisation method for file handling super class. Checks for the 
        presence of data files for the obsid. Sets file links.
        """

        super().__init__(obsid, 
                         data_dir    = data_dir,
                         logfilename = logfilename,
                         tasklogdir  = tasklogdir,
                         output_to_terminal = output_to_terminal,
                         output_to_file     = output_to_file)

        _logger.info(f'Creating ObsID instance for Obs ID: {obsid}.')

        self.parse_PPS_dir()

        _logger.debug('Finished with ObsID.__init__')

    @property
    def files(self):
        """Dictionary with lists of data files."""
        return self._files        

    def basic_setup(self, 
                    repo: str         = None,
                    overwrite: bool   = False,
                    rerun: bool       = False,
                    recalibrate: bool = False,
                    run_epproc: bool  = True,
                    run_emproc: bool  = True,
                    run_rgsproc: bool = True,
                    run_epchain: bool = False,
                    run_emchain: bool = False,
                    **kwargs):
        """
        Function to do all basic analysis tasks. The function will:

        1. Download data by calling 'download_ODF_data'
        2. Call the function 'calibrate_odf'

            A. Run 'cifbuild'
            B. Run 'odfingest'

        3. Run 'epproc' -OR- 'epchain'
        4. Run 'emproc' -OR- 'emchain'
        5. Run 'rgsproc'

        If 'run_epchain' is set to 'True', then 'epproc' will not run.
        If 'run_emchain' is set to 'True', then 'emproc' will not run.

        All input arguments for 'download_ODF_data' and 'calibrate_odf'
        can be passed to 'basic_setup'.

        Parameters
        ----------
        repo : str, optional
            Which repository to use to download data. Accepted values are, 
            'ESA' (data from the XSA), 
            'NASA' (data from the HEASARC), 
            'AWS' (data from AWS s3 bucket (NASA)), 
            'Fornax' (if user is on Fornax),
            'SciServer' (if user is on SciServer).
            Defaults to 'ESA' ('XSA') or set by sas_config file.
        overwrite : bool, optional
            If True will force overwrite of data if obsid data already exists 
            in 'data_dir/obsid'. Defaults to False.
        rerun : bool, optional
            Rerun the 'procs' or 'chains'.
            Defaults to False.
        recalibrate : bool, optional
            Rerun 'cifbuild' and 'odfingest'.
            Defaults to False.
        run_epproc : bool, optional
            Whether to run the EPIC-pn processing pipeline (`epproc`). 
            Defaults to True.
        run_emproc : bool, optional
            Whether to run the EPIC-MOS processing pipeline (`emproc`). 
            Defaults to True.
        run_rgsproc : bool, optional
            Whether to run the RGS processing pipeline (`rgsproc`). 
            Defaults to True.
        run_epchain : bool, optional
            Whether to run the EPIC-pn chain-level pipeline (`epchain`). 
            Defaults to False.
        run_emchain : bool, optional
            Whether to run the EPIC-MOS chain-level pipeline (`emchain`). 
            Defaults to False.
        **kwargs
            Additional keyword arguments passed to 'download_ODF_data' and 
            'calibrate_odf'.

        Raises
        ------
        ValueError
            Download repository not recognized.
        EnvironmentError
            LHEASOFT is not set. Please initialise HEASOFT.
        EnvironmentError
            SAS_DIR is not defined. Please initialise SAS.
        EnvironmentError
            SAS_CCFPATH not set. Please define it.
        """

        _logger.debug('Starting basic_setup')
        # Set data_dir and sub dirs
        data_dir = kwargs.get('data_dir', None)
        if data_dir:
            self._data_dir._make_dir(data_dir)
        self._create_obs_sub_dirs()

        # Deal with the rest of the inputs.
        if repo: 
            self._set_repo(repo)

        # Checking LHEASOFT, SAS_DIR and SAS_CCFPATH
        lheasoft = os.environ.get('LHEASOFT')
        if not lheasoft:
            _logger.error('LHEASOFT is not set. Please initialise HEASOFT.')
            raise EnvironmentError('LHEASOFT is not set. Please initialise HEASOFT.')
        else:
            _logger.info(f'LHEASOFT = {lheasoft}')

        sasdir = os.environ.get('SAS_DIR')
        if not sasdir:
            _logger.error('SAS_DIR is not defined. Please initialise SAS.')
            raise EnvironmentError('SAS_DIR is not defined. Please initialise SAS.')
        else:
            _logger.info(f'SAS_DIR = {sasdir}') 

        sas_ccfpath = os.environ.get('SAS_CCFPATH')
        if not sas_ccfpath:
            _logger.error('SAS_CCFPATH not set. Please define it.')
            raise EnvironmentError('SAS_CCFPATH not set. Please define it.')
        else:
            _logger.info(f'SAS_CCFPATH = {sas_ccfpath}')
        
        os.chdir(self.data_dir)
        _logger.info(f'Changed directory to {self.data_dir}')
        if self._output_to_terminal:
            print(f'''

            Starting SAS session

            Data directory = {self.data_dir}

            ''')

        # Download the data
        _logger.debug('Call download_ODF_data')
        self.download_ODF_data(overwrite        = overwrite,
                               proprietary      = kwargs.get('proprietary', False),
                               credentials_file = kwargs.get('credentials_file', None),
                               encryption_key   = kwargs.get('encryption_key', None))

        self._create_obs_sub_dirs()

        verbosity     = kwargs.get('verbosity', None)
        old_verbosity = None
        if verbosity:
            old_verbosity = os.environ.get('SAS_VERBOSITY')
            if isinstance(verbosity, numbers.Number):
                verbosity = f'{verbosity}'
            _logger.debug(f'Temporarily setting verbosity to {verbosity}')
            os.environ['SAS_VERBOSITY'] = verbosity

        # Calibrate ODF data
        _logger.debug('Call calibrate_odf')
        self.calibrate_odf(odf_dir        = kwargs.get('odf_dir', None),
                           ccf_cif        = kwargs.get('sas_ccf', None),
                           sum_sas        = kwargs.get('sas_odf', None),
                           cifbuild_opts  = kwargs.get('cifbuild_opts', {}),
                           odfingest_opts = kwargs.get('odfingest_opts', {}),
                           recalibrate    = recalibrate)

        # Run basic processing
        if run_epproc and not run_epchain:
            _logger.debug('Run epproc')
            self._run_analysis('epproc',
                                kwargs.get('epproc_args', {}),
                                rerun   = rerun,
                                logFile = 'epproc.log')
        
        if run_epchain:
            _logger.debug('Run epchain')
            self._run_analysis('epchain',
                                kwargs.get('epchain_args', {}),
                                rerun   = rerun,
                                logFile = 'epchain.log')

        if run_emproc and not run_emchain:
            _logger.debug('Run emproc')
            self._run_analysis('emproc',
                                kwargs.get('emproc_args', {}),
                                rerun   = rerun,
                                logFile = 'emproc.log')
            
        if run_emchain:
            _logger.debug('Run emchain')
            self._run_analysis('emchain',
                                kwargs.get('emchain_args', {}),
                                rerun   = rerun,
                                logFile = 'emchain.log')
            
        if run_rgsproc:
            _logger.debug('Run rgsproc')
            self._run_analysis('rgsproc',
                                kwargs.get('rgsproc_args', {}),
                                rerun   = rerun,
                                logFile = 'rgsproc.log')
        
        #if run_omichain:
        #    self._run_analysis('omichain',
        #                        kwargs.get('omichain_args', []),
        #                        rerun   = rerun,
        #                        logFile = 'omichain.log')

        if old_verbosity:
            _logger.debug(f'Resetting verbosity to {old_verbosity}')
            os.environ['SAS_VERBOSITY'] = old_verbosity
        
        _logger.debug('Exiting basic_setup')
        return
    
    def calibrate_odf(self,
                      obs_dir: str = None,
                      odf_dir: str = None,
                      ccf_cif: str = None,
                      sum_sas: str = None,
                      cifbuild_opts: dict  = {},
                      odfingest_opts: dict = {},
                      recalibrate: bool    = False):
        """
        Function to run 'cifbuild' and 'odfingest' on ODF files.
        
        If obs_dir exists it will search it and any subdirectories for the 
        ccf.cif and SUM.SAS files. Will not rerun calibration if the ccf.cif 
        and SUM.SAS files exist, unless recalibrate = True.

        Optionally the paths to the ccf.cif and SUM.SAS files can be given 
        through sas_ccf and sas_odf respectively.

        Parameters
        ----------
        obs_dir : str, optional
            Path to the obs directory. By default will use the obs_dir in the 
            default data_dir (data_dir/obsid).
        odf_dir : str, optional
            The directory with the ODF files. By default will search the obs_dir
            for the ODF directory (obs_dir/ODF).
        ccf_cif : str, optional
            Path to the Calibration Configuration File (ccf.cif). 
            Defaults to None.
        sum_sas : str, optional
            Path to the *SUM.SAS file. Defaults to None.
        cifbuild_opts : dict, optional
            Additional keyword options passed to the SAS `cifbuild` task.
            Defaults to an empty dictionary.
        odfingest_opts : dict, optional
            Additional keyword options passed to the SAS `odfingest` task.
            Defaults to an empty dictionary.
        recalibrate : bool, optional
            Whether to force recalibration even if calibration products already 
            exist.
            Defaults to False.

        Raises
        ------
        IsADirectoryError
            Observation directory: {self.obs_dir} does not exist.
        FileNotFoundError
            ODF directory and files not found.
        """

        # Check obs_dir passed in by user
        if obs_dir and not os.path.isdir(obs_dir):
            _logger.error(f'Observation directory: {obs_dir} provided '\
                           'by the user does not exist!')
            raise IsADirectoryError(f'Observation directory: {obs_dir} '\
                                     'does not exist!')
        elif obs_dir:
            _logger.debug(f'User set obs_dir: {obs_dir}')
            self.obs_dir = obs_dir

        self._create_obs_sub_dirs()

        _logger.info(f'Observation directory = {self.obs_dir}')

        if odf_dir and not os.path.isdir(odf_dir):
            _logger.error(f'ODF directory: {odf_dir} provided '\
                           'by the user does not exist!')
            raise IsADirectoryError(f'ODF directory: {odf_dir} does not exist!')
        elif odf_dir:
            _logger.debug(f'User set odf_dir: {odf_dir}')
            self.odf_dir = odf_dir
        
        if cifbuild_opts is None: cifbuild_opts = {}
        self.cifbuild_opts = cifbuild_opts
        _logger.debug(f'cifbuild_opts = {cifbuild_opts}')
        if odfingest_opts is None: odfingest_opts = {}
        self.odfingest_opts = odfingest_opts
        _logger.debug(f'odfingest_opts = {odfingest_opts}')

        # Runs calibration if recalibrate = True. Default recalibrate = False
        # Else, looks for ccf.cif and *SUM.SAS files.
        # If ccf.cif and *SUM.SAS files are not found then will run calibration.
        
        if recalibrate:
            # Check if ODF files exist.
            if len(os.listdir(self.odf_dir)) == 0:
                _logger.error('No files found in ODF directory!')
                print('No files found in ODF directory! Try downloading '\
                        'data again.')
                raise FileNotFoundError('ODF files not found!')
            _logger.debug('Run calibration')
            self._run_calibration(cifbuild_opts,odfingest_opts)
            # No need for further checks recalibration run. Return control to 
            # calling function.
            return
        else:
            ccf_exists = False
            SUM_exists = False

            # User provided ccf.cif file.
            if ccf_cif and not os.path.exists(ccf_cif):
                _logger.error(f'ccf.cif file {odf_dir} provided by the user does not exist!')
            elif ccf_cif:
                self.ccf_cif = ccf_cif
                ccf_exists   = True

            # Looking for ccf.cif file.
            if not ccf_exists:
                _logger.info(f'Searching for ccf.cif file ...')
                ccf_exists = self._check_for_ccf_cif()
                # Will only accept locally generated calibration files. 
                # No PPS CALIND file accepted.
                if ccf_exists and 'ccf.cif' in self.ccf_cif:
                    ccf_exists = True
                else:
                    ccf_exists = False

            # User provided *SUM.SAS file.
            if sum_sas and not os.path.exists(sum_sas):
                _logger.error(f'*SUM.SAS file {sum_sas} provided by the user does not exist!')
            elif ccf_cif:
                self.sas_odf = sum_sas
                SUM_exists   = True

            # Looking for *SUM.SAS file.
            if not SUM_exists:
                _logger.info(f'Searching for *SUM.SAS file ...')
                SUM_exists = self._check_for_SUM_SAS()

            if ccf_exists and SUM_exists:
                _logger.info(f'SAS_CCF = {self.ccf_cif}')
                _logger.info(f'SAS_ODF = {self.sas_odf}')
            else:
                # If either the ccf.cif or *SUM.SAS files are not present, 
                # then run calibration.
                self._run_calibration(cifbuild_opts,odfingest_opts) 

            self.get_active_instruments()

            # Exit the calibrate_odf function. Everything is set.
        
        self._files['ODF'] = self._get_list_of_ODF_files()

        _logger.debug('Exiting calibrate_odf')
        return
    
    def download_ODF_data(self,
                          repo: str = None,
                          data_dir: str = None,
                          overwrite: bool = False,
                          proprietary: bool = False,
                          credentials_file: str = None,
                          encryption_key: str = None):
        """
        This handles preliminary setup for downloading ODF data files, then 
        calls download_data from sasutils. If ODF files are present then will 
        not download the files again, unless overwrite=True.

        Parameters
        ----------
        repo : str, optional
            Which repository to use to download data. Accepted values are, 
            'ESA' (data from the XSA), 
            'NASA' (data from the HEASARC), 
            'AWS' (data from AWS s3 bucket (NASA)), 
            'Fornax' (if user is on Fornax),
            'SciServer' (if user is on SciServer).
            Defaults to 'ESA' ('XSA') or set by sas_config file.
        data_dir : str | Path, optional
            Path to directory where the data will be downloaded. Automatically 
            creates directory 'data_dir/obsid'. 
            Default from sas_config file, or current working directory.
        overwrite : bool, optional
            If True will force overwrite of data if obsid data already exists 
            in 'data_dir/obsid'. 
            Defaults to False.
        proprietary : bool, optional
            Flag for downloading proprietary data from the XSA at ESA. 
            Defaults to False.
        credentials_file : str, optional
            Path and filename of file containing XSA username and password. For 
            proprietary data only. (If not given then astroquery will ask user 
            for username and password.) 
            Defaults to None.
        encryption_key : str, optional
            Encryption key for proprietary data, a string 32 characters long. 
            -OR- path to file containing ONLY the encryption key. Note: ONLY 
            used for data from the HEASARC. 
            Defaults to None.

        Raises
        ------
        ValueError
            Download repository not recognized.
        """
        
        # Set data_dir and sub dirs
        if data_dir:
            self._data_dir._make_dir(data_dir)
        self._create_obs_sub_dirs()

        if repo: 
            self._set_repo(repo)

        # Checks if obs_dir exists. 
        # Removes it if overwrite = True. Default overwrite = False.
        call_download_data = True
        if os.path.exists(self.obs_dir):
            _logger.info(f'Existing directory for {self._obsid} found ...')
            if overwrite:
                # If obs_dir exists and overwrite = True then remove obs_dir.
                _logger.info(f'Removing existing directory {self.obs_dir} ...')
                shutil.rmtree(self.obs_dir)
            else:
                # Check for files
                # Check for (in this order): odf_dir, ODF files, MANIFEST
                if os.path.exists(self.odf_dir):
                    # odf_dir exists
                    if len(os.listdir(self.odf_dir)) != 0:
                        # If files exist in odf_dir
                        manifest_exists = self._check_for_manifest()
                        if manifest_exists:
                            # If MANIFEST exists
                            _logger.debug(f'Existing ODF directory {self.odf_dir} found ...')
                            _logger.info(f'Data found in {self.odf_dir} not downloading again.')
                            call_download_data = False
                        else:
                            # If MANIFEST does not exist
                            _logger.info(f'MANIFEST missing from {self.odf_dir}. Will download data.')
                            shutil.rmtree(self.odf_dir)
                    else:
                        # If no files in odf_dir
                        _logger.info(f'ODF files missing from {self.odf_dir}. Will download data.')
                        shutil.rmtree(self.odf_dir)
                else:
                    # If odf_dir does not exist
                    _logger.info(f'Existing ODF directory missing. Will download data.')

        if call_download_data:
            _logger.info(f'Will download ODF data for Obs ID {self._obsid}.')

            # Function for downloading XMM data files.
            dl_data(self._obsid,
                    self.obs_dir,
                    level          = 'ODF',
                    overwrite      = overwrite,
                    repo           = self.repo,
                    proprietary    = proprietary,
                    encryption_key = encryption_key,
                    credentials_file = credentials_file)
            
        _logger.info(f'Data directory: {self.data_dir}')
        _logger.info(f'ObsID directory: {self.obs_dir}')
        self._files['ODF'] = self._get_list_of_ODF_files()

        return
        
    def download_PPS_data(self,
                          repo: str = None,
                          data_dir: str = None,
                          overwrite: bool = False,
                          proprietary: bool = False,
                          credentials_file: str = None,
                          encryption_key: str = None,
                          PPS_subset: bool = False,
                          instname: str = None,
                          expflag: str = None,
                          expno: str = None,
                          product_type: str = None,
                          datasubsetno: str = None,
                          sourceno: str = None,
                          extension: str = None,
                          filename: str = None,
                          **kwargs
                         ):
        """
        This handles preliminary setup for downloading PPS data files, then 
        calls download_data from sasutils. If PPS files are present then will 
        not download the files again, unless overwrite=True.

        If only a subset of PPS files is needed (i.e. not every thing) then set
        PPS_subset to True. The remaining inputs are used for downloading groups 
        of PPS files using a particular file pattern. Using these requires an 
        understanding of PPS filenames.

        Parameters
        ----------
        repo : str, optional
            Which repository to use to download data. Accepted values are, 
            'ESA' (data from the XSA), 
            'NASA' (data from the HEASARC), 
            'AWS' (data from AWS s3 bucket (NASA)), 
            'Fornax' (if user is on Fornax),
            'SciServer' (if user is on SciServer).
            Defaults to 'ESA' ('XSA') or set by sas_config file.
        data_dir : str, optional
            Path to directory where the data will be downloaded. Automatically 
            creates directory 'data_dir/obsid'. 
            Default from sas_config file, or current working directory.
        overwrite : bool, optional
            If True will force overwrite of data if obsid data already exists 
            in 'data_dir/obsid'. 
            Defaults to False.
        proprietary : bool, optional
            Flag for downloading proprietary data from the XSA at ESA. 
            Defaults to False.
        credentials_file : str, optional
            Path and filename of file containing XSA username and password. For 
            proprietary data only. (If not given then astroquery will ask user 
            for username and password.) 
            Defaults to None.
        encryption_key : str, optional
            Encryption key for proprietary data, a string 32 characters long. 
            -OR- path to file containing ONLY the encryption key. Note: ONLY 
            used for data from the HEASARC. 
            Defaults to None.
        PPS_subset : bool, optional
            Set PPS_subset=True if downloading a subset of PPS.
            Defaults to False.
        instname : str, optional
            Instrument name.
            Defaults to None.
        expflag : str, optional
            Exposure flag.
            Defaults to None.
        expno : int or str, optional
            Exposure number.
            Defaults to None.
        product_type : str, optional
            PPS product type.
            Defaults to None.
        datasubsetno : str, optional
            Data subset number/character.
            Defaults to None.
        sourceno : int or str, optional
            Source number or slew step number.
            Defaults to None.
        extension : str, optional
            File format/extension.
            Defaults to None.
        filename : str, optional
            If the exact PPS file name is known, then this can be used to 
            download a single PPS file.
            Defaults to None.
        **kwargs
            Additional keyword arguments passed through to underlying download 
            handler (Astroquery).
        
        Raises
        ------
        ValueError
            Download repository not recognized.
        """
        
        # Set data_dir and sub dirs
        if data_dir:
            self._data_dir._make_dir(data_dir)
        self._create_obs_sub_dirs()

        if repo: 
            self._set_repo(repo)

        if instname or \
           expflag or \
           expno or \
           product_type or \
           datasubsetno or \
           sourceno or \
           extension:
           PPS_subset = True

        if filename:
            # Temporarily setting PPS_subset to False
            _logger.debug('filename passed in. Setting PPS_subset = False')
            PPS_subset = False
            if isinstance(filename,str):
                _logger.debug('Converting filename string to list.')
                filename = [filename]

        # Removes pps_dir if overwrite = True. Default overwrite = False.
        call_download_data = True

        _logger.debug(f'Changing into pps_dir.')
        os.chdir(self.pps_dir)
        _logger.info(f'Existing directory for PPS files for Obs ID {self._obsid} found ...')
        self._files['PPS'] = self._get_list_of_PPS_files()
        # Handle things differently if PPS_subset or filename for download
        if filename:
            # If filename is passed in only download if overwrite=True or if files are not there
            if overwrite:
                for file in filename:
                    if os.path.exists(file):
                        _logger.debug(f'Removing {file}')
                        os.remove(file)
                _logger.info(f'Downloading filenames from list. Will silently overwrite any pre-existing files.')
            else:
                file_remove = []
                for file in filename:
                    if os.path.abspath(file) in self._files['PPS']:
                        # File is already there, remove it from the list
                        _logger.debug(f'{file} already present.')
                        file_remove.append(file)
                for file in file_remove:
                    filename.remove(file)
                if len(filename) == 0:
                    # All files requested are present! No need to download anything
                    _logger.debug('All files requested are already present. Not downloading again.')
                    call_download_data = False
                else:
                    _logger.debug('Requested files not found. Will download.')
        elif PPS_subset:
            # If PPS_subset then download files no matter what
            _logger.info(f'Downloading subset of PPS data. Will silently overwrite any pre-existing files.')
        else:
            # If downloading ALL PPS files
            if overwrite:
                # If obs_dir exists and overwrite = True then remove pps_dir.
                _logger.debug(f'Changing into obs_dir.')
                os.chdir(self.obs_dir)
                _logger.info(f'Removing existing PPS directory {self.pps_dir} ...')
                shutil.rmtree(self.pps_dir)
            else:
                # Check for files
                if len(self._files['PPS']) > 0:
                    _logger.info(f'Data found in {self.pps_dir} not downloading again.')
                    call_download_data = False

        # No matter what, reset overwrite = False 
        # Because 'overwrite' is passed into 'dl_data', and 'overwrite' in
        # 'dl_data' will remove the WHOLE obs_dir.
        overwrite = False

        if call_download_data:
            _logger.info(f'Will download PPS data for Obs ID {self._obsid}.')
            # Function for downloading XMM data files.
            dl_data(self._obsid,
                    self.obs_dir,
                    level          = 'PPS',
                    overwrite      = overwrite,
                    repo           = self.repo,
                    proprietary      = proprietary,
                    encryption_key   = encryption_key,
                    credentials_file = credentials_file,
                    PPS_subset   = PPS_subset,
                    instname     = instname,
                    expflag      = expflag,
                    expno        = expno,
                    product_type = product_type,
                    datasubsetno = datasubsetno,
                    sourceno     = sourceno,
                    extension    = extension,
                    filename     = filename,
                    **kwargs)
            
        _logger.info(f'Data directory: {self.data_dir}')
        _logger.info(f'ObsID directory: {self.obs_dir}')
        self._files['PPS'] = self._get_list_of_PPS_files()
        self.parse_PPS_dir()

        return
    
    def download_ALL_data(self,
                          repo: str = None,
                          data_dir: str = None,
                          overwrite: bool = True,
                          proprietary: bool = False,
                          credentials_file: str = None,
                          encryption_key: str = None):
        """
        This function assumes you want to overwrite everything in the
        obs_dir. Makes no checks.

        This handles preliminary setup for downloading both ODF and 
        PPS data files, then calls download_data from sasutils.

        Parameters
        ----------
        repo : str, optional
            Which repository to use to download data. Accepted values are, 
            'ESA' (data from the XSA), 
            'NASA' (data from the HEASARC), 
            'AWS' (data from AWS s3 bucket (NASA)), 
            'Fornax' (if user is on Fornax),
            'SciServer' (if user is on SciServer).
            Defaults to 'ESA' ('XSA') or set by sas_config file.
        data_dir : str, optional
            Path to directory where the data will be downloaded. Automatically 
            creates directory 'data_dir/obsid'. 
            Default from sas_config file, or current working directory.
        overwrite : bool, optional
            If True will force overwrite of data if obsid data already exists 
            in 'data_dir/obsid'. 
            Defaults to True.
        proprietary : bool, optional
            Flag for downloading proprietary data from the XSA at ESA. 
            Defaults to False.
        credentials_file : str, optional
            Path and filename of file containing XSA username and password. For 
            proprietary data only. (If not given then astroquery will ask user 
            for username and password.) 
            Defaults to None.
        encryption_key : str, optional
            Encryption key for proprietary data, a string 32 characters long. 
            -OR- path to file containing ONLY the encryption key. Note: ONLY 
            used for data from the HEASARC. 
            Defaults to None.
        
        Raises
        ------
        ValueError
            Download repository not recognized.
        """
        
        # Set data_dir
        if data_dir:
            self._data_dir._make_dir(data_dir)
        if repo: 
            self._set_repo(repo)

        # Checks if obs_dir exists and removes it.

        if os.path.exists(self.obs_dir):
            _logger.debug(f'Existing directory for {self._obsid} found ...')
            _logger.info(f'Removing existing directory {self.obs_dir} ...')
            shutil.rmtree(self.obs_dir)

        _logger.info(f'Will download ALL data for Obs ID {self._obsid}.')

        # Function for downloading XMM data files.
        dl_data(self._obsid,
                self.obs_dir,
                level          = 'ALL',
                overwrite      = overwrite,
                repo           = self.repo,
                proprietary    = proprietary,
                encryption_key = encryption_key,
                credentials_file = credentials_file)

        # Makes sure all sub dirs are there
        self._create_obs_sub_dirs()
            
        _logger.info(f'Data directory: {self.data_dir}')
        _logger.info(f'ObsID directory: {self.obs_dir}')
        self._files['ODF'] = self._get_list_of_ODF_files()
        self._files['PPS'] = self._get_list_of_PPS_files()

        return
    
    def run_MyTask(self, 
                   taskname: str, 
                   inargs: dict | list | str = {}, 
                   **kwargs):
        """
        This acts as a wrapper around 'MyTask'. This provides a way of calling
        SAS tasks, while using the values set when the 'ObsID' object was 
        instantiated.
        
        Parameters
        ----------
        taskname : str
            Name of the SAS task to be run.
        inargs : dict | list | str
            Input arguments for the SAS task.
        logfilename : str, optional
            Name of log file where all output will be written. Overrides 
            default log file names. Defaults to either {obsid}.log or 
            {taskname}.log.
        tasklogdir : str, optional
            Directory for log files. Overrides default log directory. Defaults 
            to work_dir.
        output_to_terminal : bool, optional
            Whether to print log output to the terminal.
            Defaults to True.
        output_to_file : bool, optional
            Whether to write log output to a file.
            Defaults to False.
        """

        MT = MyTask(taskname, inargs, 
                    logfilename = kwargs.get('logfilename', self._logfilename), 
                    tasklogdir  = kwargs.get('tasklogdir', self.work_dir),
                    output_to_terminal = kwargs.get('output_to_terminal', self._output_to_terminal), 
                    output_to_file     = kwargs.get('output_to_file', self._output_to_file),).run()

    def quick_eplot(self,fits_event_list_file: str,
                    image_file: str = 'image.fits',
                    xcolumn: str = 'X',
                    ycolumn: str = 'Y',
                    ximagesize: str | int = '600',
                    yimagesize: str | int = '600',
                    expression: str = None,
                    vmin: float | int = 1.0,
                    vmax: float | int = 10.0,
                    **kwargs
                   ):
        """
        Quick plot function for EPIC event lists. Uses 'evselect' to create a 
        FITS image file. All standard inputs to 'MyTask' can be passed in as 
        optional arguments.

        Parameters
        ----------
        fits_event_list_file : str
            Filename of event list in FITS format
        image_file : str, optional
            Output filename of the image FITS file, by default 'image.fits'
        xcolumn : str, optional
            FITS file header name for X column data, by default 'X'
        ycolumn : str, optional
            FITS file header name for Y column data, by default 'Y'
        ximagesize : str | int, optional
            Output image X resolution in pixels, by default '600'
        yimagesize : str | int, optional
            Output image Y resolution in pixels, by default '600'
        expression : str, optional
            Filtering expression to be used for 'evselect', by default None
        vmin : float | int, optional
            Min value for color map, by default 1.0
        vmax : float | int, optional
            Max value for color map, by default 10.0
        xlabel : str, optional 
            X axis plot label, by default RA
        ylabel : str, optional 
            Y axis plot label, by default DEC
        title : str, optional 
            Plot title, by default {instrument} Image
        save_file : bool, optional
            Whether or not to save an image of the plot, by default False
        out_fname : str, optional
            Output filename of the plot image file, by default image.png

        Returns
        -------
        Axes
            Handle to the plot axis.
        """

        # Change to work directory.
        if os.getcwd() != self.work_dir:
            os.chdir(self.work_dir)
            _logger.debug(f'Changing to work_dir: {self.work_dir}')
        
        if isinstance(ximagesize, numbers.Number):
            ximagesize = str(ximagesize)
        if isinstance(yimagesize, numbers.Number):
            yimagesize = str(yimagesize)
        
        inargs = {'table' : fits_event_list_file, 
                  'withimageset' : 'yes',
                  'imageset' : image_file, 
                  'xcolumn' : xcolumn, 
                  'ycolumn' : ycolumn, 
                  'imagebinning' : 'imageSize', 
                  'ximagesize' : ximagesize, 
                  'yimagesize' : yimagesize}
        
        if not expression is None:
            inargs['expression'] = expression

        # By default this runs silent with no output
        MyTask('evselect', inargs,
               logfilename = kwargs.get('logfilename', None),
               tasklogdir  = kwargs.get('tasklogdir', None),
               output_to_terminal = kwargs.get('output_to_terminal', False),
               output_to_file     = kwargs.get('output_to_file', False),).run()

        with fits.open(image_file) as hdu:
            instrument = hdu[0].header['INSTRUME']
        
        ax = qip(image_file,
                 xlabel = kwargs.get('xlabel', 'RA'),
                 ylabel = kwargs.get('ylabel', 'Dec'),
                 title  = kwargs.get('title', f'{instrument} Image'),
                 vmin   = vmin,
                 vmax   = vmax,
                 grid   = kwargs.get('grid', True),
                 save_file = kwargs.get('save_file', False),
                 out_fname = kwargs.get('out_fname', 'image.png'))

        return ax
    
    def quick_implot(self,image_file: str,
                     xlabel: str = "RA",
                     ylabel: str = "Dec",
                     title: str = None,
                     vmin: float = 1.0,
                     vmax: float = 10.0,
                     grid: bool = True,
                     save_file: bool = False,
                     out_fname: str = "image.png"
                    ):
        """
        Quick plot function for a FITS image file.

        This function takes a FITS image file (not an event list) and produces a quick-look
        plot of the image data.

        Parameters
        ----------
        image_file : str
            Filename of the FITS image file.
        xlabel : str, optional
            Label for the X axis. Defaults to 'RA'.
        ylabel : str, optional
            Label for the Y axis. Defaults to 'Dec'.
        title : str, optional
            Title for the plot. Defaults to '{instrument} Image'.
        vmin : float, optional
            Minimum value for the color map. Defaults to 1.0.
        vmax : float, optional
            Maximum value for the color map. Defaults to 10.0.
        grid : bool, optional
            Whether to display a grid on the plot face. Defaults to True.
        save_file : bool, optional
            Whether to save the plot as a file. Defaults to False.
        out_fname : str, optional
            Output filename for the saved plot. Defaults to 'image.png'.

        Returns
        -------
        Axes
            Handle to the plot axis.

        """

        if title is None:
            with fits.open(image_file) as hdu:
                instrument = hdu[0].header['INSTRUME']
            title = f'{instrument} Image'

        ax = qip(image_file,
                 xlabel = xlabel,
                 ylabel = ylabel,
                 title  = title,
                 vmin   = vmin,
                 vmax   = vmax,
                 grid   = grid,
                 save_file = save_file,
                 out_fname = out_fname)

        return ax
    
    def quick_lcplot(self,fits_event_list_file: str,
                     light_curve_file: str = "light_curve.fits",
                     timebinsize: str = "100",
                     tstart: float | None = None,
                     tend: float | None = None,
                     title: str = None,
                     save_file: bool = False,
                     out_fname: str = "light_curve.png",
                     **kwargs
                    ):
        """
        Quick plot function to generate a light curve.

        This function produces a light curve from a FITS event list. All 
        standard inputs to 'MyTask' may be passed as optional arguments.

        Parameters
        ----------
        fits_event_list_file : str
            Input event list in FITS format.
        light_curve_file : str, optional
            Name of the output FITS file containing the light curve.
            Defaults to 'light_curve.fits'.
        timebinsize : str, optional
            Size of the time bins. Defaults to '100'.
        tstart : float, optional
            Start time for plotting. Defaults to None.
        tend : float, optional
            End time for plotting. Defaults to None.
        title : str, optional
            Title for the plot. Defaults to '{instrument} Light Curve'.
        save_file : bool, optional
            Whether to save the plot as a file. Default is False.
        out_fname : str, optional
            Name of the output plot file. Defaults to 'light_curve.png'

        Returns
        -------
        Axes
            Plot axis handle.

        """
        
        if isinstance(timebinsize, numbers.Number):
            timebinsize = str(timebinsize)
        
        inargs = {'table'          : fits_event_list_file, 
                  'withrateset'    : 'yes',
                  'rateset'        : light_curve_file, 
                  'maketimecolumn' : 'yes', 
                  'timecolumn'     : 'TIME', 
                  'imagebinning'   : 'imageSize', 
                  'timebinsize'    : timebinsize, 
                  'makeratecolumn' : 'yes'}

        # By default this runs silent with no output
        MyTask('evselect', inargs,
               logfilename = kwargs.get('logfilename', None),
               tasklogdir  = kwargs.get('tasklogdir', None),
               output_to_terminal = kwargs.get('output_to_terminal', False),
               output_to_file     = kwargs.get('output_to_file', False),).run()

        if title is None:
            with fits.open(fits_event_list_file) as hdu:
                instrument = hdu[0].header['INSTRUME']
            title = f'{instrument} Light Curve'
        
        ax = qlcp(light_curve_file,
                  tstart = tstart,
                  tend   = tend,
                  title  = title,
                  save_file = save_file,
                  out_fname = out_fname)

        return ax
 
    def get_all_PPS_filenames(self):
        """
        This returns a list of all possible PPS filenames, regardless of
        whether or not the PPS files have already been downloaded.

        Returns
        -------
        list
            List of all PPS files for the Obs ID.
        """

        self._get_all_PPS_filenames()

        return self._PPS_file_list
    
    def parse_PPS_dir(self):
        """
        Parses the PPS directory and sets standard filenames.
        """

        self.summary_file     = None
        self.attitude_file    = None
        self.calind_file      = None
        self.EPIC_event_lists = None
        self.EPIC_images      = None
        self.EPIC_source_list = None
        self.RGS_event_lists  = None
        self.RGS_spectra      = None

        self._files['PPS'] = self._get_list_of_PPS_files()

        # If no files in pps_dir, skip the rest
        if len(self._files['PPS']) == 0:
            _logger.info('No PPS files found in PPS directory.')
            _logger.debug(f'pps_dir: {self.pps_dir}')
            return

        # Main Summary File
        summary_file = self.get_PPS_filenames_with_pattern(self._file_patterns['main_summary'])
        if summary_file:
            self.summary_file = summary_file[0]
            _logger.info(f'Observation summary file found.')
            _logger.debug(f'summary_file: {self.summary_file}')
            self.get_active_instruments()
        else:
            _logger.info('No main summary file found in PPS directory.')

        # Attitude File
        attitude_file = self.get_PPS_product_filenames(self.PPS_Products.OBS['ATTTSR_FIT'])
        if attitude_file:
            self.attitude_file = attitude_file[0]
            _logger.info(f'Attitude file found.')
            _logger.debug(f'attitude_file: {self.attitude_file}')
        else:
            _logger.info('No attitude file found in PPS directory.')

        # Calibration Index File (CALIND)
        calind_file = self.get_PPS_product_filenames(self.PPS_Products.OBS['CALIND_FIT'])
        if calind_file:
            self.calind_file = calind_file[0]
            _logger.info(f'Calibration index (CALIND) file found.')
            _logger.debug(f'calind_file: {self.calind_file}')
        else:
            _logger.info('No calibration index (CALIND) file found in PPS directory.')

        # EPIC Event Lists
        self.EPIC_event_lists = self.get_PPS_filenames_with_pattern(self._file_patterns['EPIC_event_lists'])
        if self.EPIC_event_lists:
            self.EPIC_event_lists.sort()
            _logger.info(f'EPIC event lists found.')
            for file in self.EPIC_event_lists:
                _logger.debug(f' >{file}')
        else:
            _logger.info('No EPIC event lists found in PPS directory.')

        # EPIC Images
        self.EPIC_images = self.get_PPS_filenames_with_pattern(self._file_patterns['EPIC_images'])
        if self.EPIC_images:
            self.EPIC_images.sort()
            _logger.info(f'EPIC FITS images found.')
            for file in self.EPIC_images:
                _logger.debug(f' >{file}')
        else:
            _logger.info('No EPIC images (FITS) found in PPS directory.')

        # EPIC Source List
        self.EPIC_source_list = self.get_PPS_product_filenames(self.PPS_Products.EPIC['OBSMLI_FIT'])
        if self.EPIC_source_list:
            self.EPIC_source_list.sort()
            _logger.info(f'EPIC source list found.')
            for file in self.EPIC_source_list:
                _logger.debug(f' >{file}')
        else:
            _logger.info('No EPIC source list found in PPS directory.')

        # RGS Event Lists
        self.RGS_event_lists = self.get_PPS_filenames_with_pattern(self._file_patterns['RGS_event_lists'])
        if self.RGS_event_lists:
            self.RGS_event_lists.sort()
            _logger.info(f'RGS event lists found.')
            for file in self.RGS_event_lists:
                _logger.debug(f' >{file}')
        else:
            _logger.info('No RGS event lists found in PPS directory.')

        # RGS Spectra
        self.RGS_spectra = self.get_PPS_filenames_with_pattern(self._file_patterns['RGS_spectra'])
        if self.RGS_spectra:
            self.RGS_spectra.sort()
            _logger.info(f'RGS spectra found.')
            for file in self.RGS_spectra:
                _logger.debug(f' >{file}')
        else:
            _logger.info('No RGS spectra (FITS) found in PPS directory.')

        _logger.debug('Exiting parse_PPS_dir.')
        return
    
    def run_cifbuild(self):
        """
        Runs 'cifbuild' for this Obs ID. Must have --at least one-- PPS FITS 
        file in the PPS directory to get the observation date from the header.
        """

        _logger.debug('Entering run_cifbuild.')

        obs_date = None

        # Finds a FITS file and looks for 'DATE-OBS' in the header
        for file in self._files['PPS']:
            _, ext = os.path.splitext(file)
            if ext == '.FTZ' or ext == '.FIT':
                header = fits.getheader(file)
                if 'DATE-OBS' in header:
                    obs_date = header['DATE-OBS']
                    _logger.debug(f'Obs Date found: {obs_date}')
                    break
        
        # Failsafe. Downloads Obs ID summary file.
        if obs_date is None:
            _logger.debug('Obs Date not found. Looking in Obs ID summary file.')
            summary_file = self.get_main_summary_filename()
            with open(summary_file, "r", encoding="utf-8") as file:
                html_content = file.readlines()
            for line in html_content:
                if re.search('<tr><td class="string">Start time</td><td class="string">:</td><td class="string">.*</td></tr>',line):
                    obs_date = re.findall('<tr><td class="string">Start time</td><td class="string">:</td><td class="string">(.*)</td></tr>',line)
                    obs_date = obs_date[0]
                    _logger.debug(f'Obs Date found: {obs_date}')

        _logger.debug('Running cifbuild.')
        MyTask('cifbuild',{'observationdate' : obs_date}).run()

        _ = self._check_for_ccf_cif()
        _logger.info('SAS_CCF = {0}'.format(self.ccf_cif))

        return

    def find_event_list_files(self, print_output: bool = True):
        """
        Checks the observation directory (obs_dir) for basic unfiltered 
        event list files created by 'epproc', 'emproc', 'epchain', 
        'emchain', and 'rgsproc'.

        Adds them to 'files' dictrionary with the keys:

            'PNevt_list'
            'M1evt_list'
            'M2evt_list'
            'R1evt_list'
            'R2evt_list'

        Parameters
        ----------
        print_output : bool, optional
            Print list of files found, by default True
        """

        self._find_event_list_files(print_output = print_output)

        return
    
    def get_main_summary_filename(self):
        """
        Returns the filename of the main summary (HTML) file. Checks if it has 
        been downloaded, and if not it will download the file.
        """

        summary_filename = self.get_PPS_filenames_with_pattern(self._file_patterns['main_summary'])

        if not summary_filename:
            download_filename = f'P{self._obsid}OBX000SUMMAR0000.HTM'
            self.download_PPS_data(filename=download_filename)

        summary_filename = self.get_PPS_filenames_with_pattern(self._file_patterns['main_summary'])[0]

        return summary_filename
    
    def clear_obs_dir(self):
        """
        Function to remove all files and subdirectories from the obs_dir.
        """
        if os.path.exists(self.obs_dir):
            os.chdir(self.data_dir)
            _logger.info(f'Removing existing directory {self.obs_dir} ...')
            shutil.rmtree(self.obs_dir)

        return

    def clear_work_dir(self):
        """
        Function to remove all files and subdirectories from the work_dir.
        """
        if os.path.exists(self.work_dir):
            _logger.info(f'Removing existing directory {self.work_dir} ...')
            shutil.rmtree(self.work_dir)
            os.mkdir(self.work_dir)

        return

    def make_work_dir(self):
        """
        Function to make a work directory in the obs_dir.

        Will also make the obs_dir if it doesn't exist.
        """

        if not os.path.exists(self.obs_dir):
            _logger.info(f'Creating {self.obs_dir} ...')
            os.mkdir(self.obs_dir)

        if not os.path.exists(self.work_dir):
            _logger.info(f'Creating {self.work_dir} ...')
            os.mkdir(self.work_dir)
        
        return

    def resolve_obs_dir(self):
        """
        Finds files in the obs_dir and stores paths and file names in 
        self.files.
        """

        self._files['ODF'] = self._get_list_of_ODF_files()
        self._files['PPS'] = self._get_list_of_PPS_files()
        self._files['work'] = self._get_list_of_work_files()
        _ = self._check_for_ccf_cif()
        _ = self._check_for_SUM_SAS()
        self._find_event_list_files(print_output = self._output_to_terminal)
        self._find_rgs_spectra_files(print_output = self._output_to_terminal)

    def get_obs_info(self):
        """
        Retrieves information on the Obs ID using the HEASARC TAP service.

        Stores the information as a dictionary named 'obs_info'.

        Also returns the dictionary.

        Returns
        -------
        dict
            Dictionary containing the observation information from the 
            HEASARC TAP service.
        """

        tab = self.return_tap_table()

        self.obs_info = {}

        for col in tab.columns:
            self.obs_info[col] = tab[0][col]

        return self.obs_info

    def return_tap_table(self):
        """
        Retrieves information on the Obs ID using the HEASARC TAP service.

        Returns the data as an Astropy table.

        Returns
        -------
        Table
            Astropy table containing the observation information from the 
            HEASARC TAP service.
        """
        from astroquery.heasarc import Heasarc

        query = """SELECT * FROM xmmmaster WHERE obsid='{0}'""".format(self._obsid)
        tab = Heasarc.query_tap(query).to_table()

        return tab

    def get_active_instruments(self):
        """
        Checks odf summary file for which instruments were active for that odf.

        Assumes that self.sas_odf already exists and contains the correct path.
        """

        read_file = False

        # Get information about the instruments.
        self.active_instruments = {}
        # If ODF summary file is present
        if os.path.exists(self.sas_odf):
            _logger.debug('Searching *SUM.SAS file for active instruments.')
            summary_file = self.sas_odf
            with open(self.sas_odf) as inf:
                read_file = True
                lines = inf.readlines()
                for i,line in enumerate(lines):
                    if '// Instrument Record' in line:
                        active = lines[i+4][0]
                        if active == 'N': active = False
                        if active == 'Y': active = True
                        self.active_instruments[lines[i+3][0:2]] = active
        else: # Check PPS Summary File
            _logger.debug('Searching PPS Summary file for active instruments.')
            file_list = self.get_PPS_filenames_with_pattern(self._file_patterns['main_summary'])
            summary_file = file_list[0] if file_list else None
            if summary_file is not None and os.path.exists(summary_file):
                with open(summary_file, "r", encoding="utf-8") as file:
                    read_file = True
                    html_content = file.readlines()
                for line in html_content:
                    if re.search('<th class="string">Instrument</th><th class="flag">Active</th>',line):
                        inst_tuple = re.findall('>(EMOS1|EMOS2|EPN|RGS1|RGS2|OM)</a></td><td class="flag">(Y|N)</td>',line)
                        break
                for tup in inst_tuple:
                    if tup[0] == 'EMOS1': inst = 'M1'
                    if tup[0] == 'EMOS2': inst = 'M2'
                    if tup[0] == 'EPN'  : inst = 'PN'
                    if tup[0] == 'RGS1' : inst = 'R1'
                    if tup[0] == 'RGS2' : inst = 'R2'
                    if tup[0] == 'OM'   : inst = 'OM'
                    if tup[1] == 'N': active = False
                    if tup[1] == 'Y': active = True
                    self.active_instruments[inst] = active

        # Basic sanity checks
        bad_sum_file = False
        inst_list = list(self.active_instruments.keys())
        true_list = ['M1', 'M2', 'R1', 'R2', 'PN', 'OM']
        diff = set(inst_list) ^ set(true_list)
        if len(diff) > 0: bad_sum_file = True
        if bad_sum_file and read_file:
            _logger.error('Something is wrong with the summary file: {0}'.format(summary_file))

        return
    
    def write_bash_source_script(self, filename: str = 'set_env_variables.sh'):
        """
        For diagnostic purposes. Will write a bash file that can be
        sourced from the command line to set key environment variables 
        for this data set.

        SAS HAS TO BE INITIALIZED FROM THE COMMAND LINE FIRST.

        The bash file will just set 'SAS_ODF' and 'SAS_CCF' for this 
        Obs ID. All SAS tasks can then be run from the command line.

        How to use:

        In a terminal go to the Obs ID work directory and run: 

            > source set_env_variables.sh

        or

            > . set_env_variables.sh

        Parameters
        ----------
        filename : str, optional
            Output filename of the shell script. Defaults to 
            'set_env_variables.sh' in the work_dir.
        """

        os.chdir(self.work_dir)

        SAS_ODF = os.environ.get('SAS_ODF')
        SAS_CCF = os.environ.get('SAS_CCF')

        file_contents = [f'#!/bin/bash\n',
                         f'export SAS_ODF={SAS_ODF}\n',
                         f'export SAS_CCF={SAS_CCF}\n']

        with open(filename, 'w') as file:
            file.writelines(file_contents)

    def _run_analysis(self,
                      task: str, 
                      inargs: dict | list | str, 
                      rerun: bool = False,
                      logFile: str = None):
        """
        A wrapper for the wrapper. Yes. I know.

        This function is not intended to be used by the end user, but is
        only called by 'basic_setup'.

        This will check if output files are present for the selected SAS task.
        If they are, will not rerun that SAS task unless "rerun=True".

        Lists of output files are stored in the dictionary self.files{}.

        SAS Tasks that it currently works for:
            --epproc
            --epchain (Warning epchain fails in SAS v. 21)
            --emproc
            --emchain (Warning emchain fails in SAS v. 21)
            --rgsproc

        More will be added as needed.

        Parameters
        ----------
        task : str
            Name of SAS task.
        inargs : dict | list | str
            Input arguments for the SAS task to run.
        rerun : bool
            Whether to for the SAS task to rerun. Defaults to False.
        logFile : str
            Custom log file name. Defaults to '{sas task}.log'.

        Raises
        ------
        IsADirectoryError
            Obs ID directory not found.
        """

        # Make sure we are in the right place!
        if os.path.isdir(self.work_dir):
            os.chdir(self.work_dir)
            _logger.debug('Changing into work_dir')
        else:
            print(f'The directory for the observation ID ({self._obsid}) does '\
                  f'not seem to exist!\n    {self.obs_dir}')
            print('Has \'calibrate_odf\' been run?')
            raise IsADirectoryError(f'Obs ID directory for '\
                                    f'obsid = {self._obsid} not found!')
        
        _logger.debug('Finding event list files')
        self._find_event_list_files(print_output=False)
        _logger.debug('Finding speactra files')
        self._find_rgs_spectra_files(print_output=False)

        # Check if corresponding instrument was active
        out_message = {}
        _logger.debug('Check if corresponding instrument was active.')
        match task:
            case 'epproc' | 'epchain':
                active = self.active_instruments['PN']
                inst = 'EPIC-pn'
                out_message['PNevt_list'] = inst
            case 'emproc' | 'emchain':
                active = self.active_instruments['M1'] or self.active_instruments['M2']
                inst = 'EPIC-MOS'
                out_message['M1evt_list'] = inst+'1'
                out_message['M2evt_list'] = inst+'2'
            case 'rgsproc':
                active = self.active_instruments['R1'] or self.active_instruments['R2']
                inst  = 'RGS'
                out_message['R1evt_list'] = inst+'1'
                out_message['R2evt_list'] = inst+'2'

        run_ep  = False
        run_em  = False
        run_rgs = False

        if not active:
            # Instrument not active, cannot run
            _logger.info(f'{inst} was not active for this ObsID. '\
            f'Not running {task}.')
            if self._output_to_terminal:
                print(f' > {inst} was not active for this ObsID. '\
                      f'Not running {task}.')
        elif rerun:
            _logger.debug(f'rerun set as True. Running {task}.')
            # rerun, don't bother checking for event lists
            match task:
                case 'epproc' | 'epchain':
                    if active: run_ep  = True
                case 'emproc' | 'emchain':
                    if active: run_em  = True
                case 'rgsproc':
                    if active: run_rgs = True
        else:
            # If not rerun, and active instrument, then check for event lists
            match task:
                case 'epproc':
                    # Check if 'epproc' has been run.
                    # Check for event lists
                    found = False
                    for filename in self._files['PNevt_list']:
                        if re.search('.*EPN.*Evts.ds$',filename): found = True

                    # If no event lists
                    if not found: run_ep = True

                case 'epchain':
                    # Check if 'epchain' has been run.
                    # Check for event lists
                    found = False
                    for filename in self._files['PNevt_list']:
                        if re.search('.*PN.*EVLI.*FIT$',filename): found = True

                    # If no event lists
                    if not found: run_ep = True

                case 'emproc':
                    # Check if 'emproc' has been run.
                    # Check for event lists
                    found = False
                    for filename in self._files['M1evt_list']:
                        if re.search('.*EMOS1.*Evts.ds$',filename): found = True
                        
                    # If no event lists
                    if not found: run_em = True
                    
                    # Check for event lists
                    found = False
                    for filename in self._files['M2evt_list']:
                        if re.search('.*EMOS2.*Evts.ds$',filename): found = True
                    
                    # If no event lists
                    if not found: run_em = True

                case 'emchain':
                    # Check if 'emchain' has been run.
                    # Check for event lists
                    found = False
                    for filename in self._files['M1evt_list']:
                        if re.search('.*M1.*EVLI.*FIT$',filename): found = True

                    # If no event lists
                    if not found: run_em = True

                    # Check for event lists
                    found = False
                    for filename in self._files['M2evt_list']:
                        if re.search('.*M2.*EVLI.*FIT$',filename): found = True

                    # If no event lists
                    if not found: run_em = True

                case 'rgsproc':
                    # Check if 'rgsproc' has been run.
                    # Check for event lists
                    found = False
                    for filename in self._files['R1evt_list']:
                        if re.search('.*R1.*EVENLI.*FIT$',filename): found = True

                    # If no event lists
                    if not found: run_rgs = True
                    
                    # Check for event lists
                    found = False
                    for filename in self._files['R2evt_list']:
                        if re.search('.*R2.*EVENLI.*FIT$',filename): found = True

                    # If no event lists
                    if not found: run_rgs = True
        
        if run_ep or run_em or run_rgs:
            _logger.info(f'SAS command to be executed: {task}, with arguments: {inargs}')
            if self._output_to_terminal:
                print(f"   SAS command to be executed: {task}, with arguments; {inargs}")
                print(f"Running {task} ..... \n")
            MyTask(task,inargs,
                   logfilename = logFile, 
                   tasklogdir  = self.work_dir,
                   output_to_terminal = self._output_to_terminal, 
                   output_to_file     = self._output_to_file).run() # <<<<< Execute SAS task
        else:
            _logger.debug(f'Not running {task} again.')
            for k,v in out_message.items():
                num_evtli = len(self._files[k])
                if num_evtli > 0:
                    _logger.info(f" > {num_evtli} {v} event list(s) found.")
                    for x in self._files[k]:
                        _logger.debug(f'{x}')

        # Check if run sucsessfully
        self._find_event_list_files(print_output=False)
        if (len(self._files['PNevt_list']) == 0) and run_ep:
            print("Something has gone wrong. I cant find any event list files after running epproc. \n")
        if (len(self._files['M1evt_list']) == 0 and len(self._files['M2evt_list']) == 0 and run_em):
            print("Something has gone wrong. I cant find any event list files after running emproc. \n")
        if (len(self._files['R1evt_list']) == 0 and len(self._files['R2evt_list']) == 0 and run_rgs):
            print("Something has gone wrong. I cant find any event list files after running rgsproc. \n")
        self._find_rgs_spectra_files(print_output=False)
    
    def _run_calibration(self,
                         cifbuild_opts: dict | list | str,
                         odfingest_opts: dict | list | str):
        """
        --Not intended to be used by the end user. Internal use only.--

        Making this a separate function since it can be called from different 
        inside the function calibrate_odf. Prevents duplication of code.

        Parameters
        ----------
        cifbuild_opts : dict | list | str
            cifbuild input parameters.
        odfingest_opts : dict | list | str
            odfingest input parameters.

        Raises
        ------
        FileNotFoundError
            MANIFEST File not present with ODF. Incomplete number of ODF files.
        FileNotFoundError
            ccf.cif file not created.
        FileNotFoundError
            SUM.SAS file not created.
        Exception
            SAS summary file PATH mismatches odf_dir.
        """
        
        # Run cifbuild and odfingest on the new data.
        os.chdir(self.odf_dir)
        _logger.info(f'Changed directory to {self.odf_dir}')

        # Checks that the MANIFEST file is there
        exists, MANIFEST = self._check_for_manifest(return_file_name=True)
        if exists:
            _logger.info(f'File {MANIFEST} exists')
        else:
            _logger.critical('MANIFEST File not present. '\
                                 'Incomplete number of ODF files.')
            raise FileNotFoundError('MANIFEST File not present with ODF. '\
                                    'Incomplete number of ODF files.')

        # Now we start preparing the SAS_ODF and SAS_CCF
        _logger.info(f'Setting odf_dir = {self.odf_dir}')
        self._odf_dir._set_environ_variable('SAS_ODF',force=True)

        # Change to working directory
        os.chdir(self.work_dir)

        # Run cifbuild
        _logger.info(f'Running cifbuild with inputs: {cifbuild_opts} ...')
        if self._output_to_terminal:
            print(f'Running cifbuild with inputs: {cifbuild_opts} ...')
        MyTask('cifbuild',cifbuild_opts,
               logfilename = self._logfilename, 
               tasklogdir  = self.work_dir,
               output_to_terminal = self._output_to_terminal, 
               output_to_file     = self._output_to_file).run()
        
        # Check whether ccf.cif is produced or not
        ccfcif = glob.glob('ccf.cif')
        if ccfcif and os.path.exists(ccfcif[0]):
            _logger.info('CIF file {0} created'.format(ccfcif[0]))
        else:
            _logger.critical('The ccf.cif was not created.')
            raise FileNotFoundError('ccf.cif file not created.')
        
        # Sets SAS_CCF variable
        self.ccf_cif = os.path.join(self.work_dir, 'ccf.cif')
        self._ccf_cif._user_set = False
        _logger.info(f'Setting SAS_CCF = {self.ccf_cif}')

        # Now run odfingest
        _logger.debug(f'Running odfingest with inputs: {odfingest_opts} ...')
        if self._output_to_terminal:
            print(f'Running odfingest with inputs: {odfingest_opts} ...')
        MyTask('odfingest',odfingest_opts,
               logfilename = self._logfilename, 
               tasklogdir  = self.work_dir,
               output_to_terminal = self._output_to_terminal, 
               output_to_file     = self._output_to_file).run()

        # Check whether the SUM.SAS has been produced or not
        sumsas = glob.glob('*SUM.SAS')
        if sumsas and os.path.exists(sumsas[0]):
            _logger.info('SAS summary file {0} created'.format(sumsas[0]))
        else:
            _logger.critical('The SUM.SAS was not created.')
            raise FileNotFoundError('SUM.SAS file not created.')
        
        # Set the SAS_ODF to the SUM.SAS file
        self.sas_odf = os.path.join(self.work_dir, sumsas[0])
        self._sas_odf._user_set = False
        _logger.info(f'Setting SAS_ODF = {self.sas_odf}')
        
        # Check that the SUM.SAS file has the right PATH keyword
        with open(self.sas_odf) as inf:
            lines = inf.readlines()
            for line in lines:
                if 'PATH' in line:
                    key, path = line.split()
                    if os.path.abspath(path) != os.path.abspath(self.odf_dir):
                        _logger.error(f'SAS summary file PATH {path} '\
                                          f'mismatches {self.odf_dir}')
                        raise Exception(f'SAS summary file PATH {path} '\
                                        f'mismatches {self.odf_dir}')
                    else:
                        _logger.info(f'Summary file PATH keyword matches '\
                                         f'{self.odf_dir}')

        self.get_active_instruments()

        if self._output_to_terminal:
            print(f'''\n\n
            SAS_CCF = {self.ccf_cif}
            SAS_ODF = {self.sas_odf}
            \n''')

        return


class _EPICPPSFile:
    """
    A special class for EPIC PPS event lists, light curves, and FITS image 
    files.

    Parameters
    ----------
    filename : str
        The PPS filename.
    """

    def __init__(self,filename):

        self._local      = os.path.exists(filename)
        self._local_path = os.path.dirname(filename)
        self._filename   = os.path.basename(filename)
        self.data_dir   = '/'.join(self._local_path.split("/")[:-2])
        self._parse_filename()
        self._aw3_path   = os.path.join('s3://nasa-heasarc/xmm/data/rev0/',self._obsid,'PPS')

    def __getitem__(self,ext):
        with fits.open(self._filename,use_fsspec=True,fsspec_kwargs={"anon": True}) as hdul:
            return hdul[ext]

    def __repr__(self):
        return (f"<PPSFile ObsID={self._obsid}, Inst={self._inst_id}, "
                f"Exp={self._exp_flag}{self._exp_num}, Type={self._prod_type}, "
                f"Format={self._format}>")

    @property
    def name(self):
        """The filename."""
        return self._filename

    @property
    def link(self):
        """Either the local path to the file, or the link to the location on the 
        HEASARC's AWS S3 bucket.
        """
        local = os.path.join(self._local_path,self._filename)
        if os.path.exists(local):
            self._local = True
            filename = os.path.join(self._local_path,self._filename)
        else:
            filename = os.path.join(self._aw3_path,self._filename)
        return str(filename)
    
    @property
    def return_instance(self):
        """
        Returns an XMM file object, either XMMEventList, XMMFits, or 
        XMMLightCurve, depending on the type of file.

        Returns
        -------
        XMMEventList | XMMFits | XMMLightCurve
            Special file class.
        """

        from pysas.xmmio import XMMEventList, XMMLightCurve, XMMFits

        if self._type == 'event_list':
            return XMMEventList(self.link)
        elif self._type == 'image':
            return XMMFits(self.link)
        elif self._type == 'light_curve':
            return XMMLightCurve.lcurve_from_file(self.link)

    def _parse_filename(self):
        """
        Parses a 31-character XMM-Newton PPS filename and stores the 
        components as instance variables in 'self'.
        
        Format: POOOOOOOOOODDZEEETTTTTTSXXX.FFF
        """
        # Extract using strict string slicing
        self._obsid      = self._filename[1:11]   # OOOOOOOOOO
        self._inst_id    = self._filename[11:13]  # DD
        self._exp_flag   = self._filename[13:14]  # Z
        self._exp_num    = self._filename[14:17]  # EEE
        self._prod_type  = self._filename[17:23]  # TTTTTT
        self._subset_num = self._filename[23:24]  # S
        self._source_num = self._filename[24:27]  # XXX
        self._format     = self._filename[28:]    # FFF

        if 'EVLI' in self._prod_type:
            self._type = 'event_list'
        elif 'IMAGE_' in self._prod_type:
            self._type = 'image'
        elif 'FBKTSR' in self._prod_type:
            self._type = 'light_curve'

        return
    
    def download(self, overwrite: bool = False):
        """
        This will download a single PPS file. If the PPS file is present then it 
        will not download the file again, unless overwrite=True. Calls 
        download_data from sasutils. 

        Parameters
        ----------
        overwrite : bool, optional
            If True will force overwrite of data if obsid data already exists 
            in 'data_dir/obsid'. 
            Defaults to False.
        
        Raises
        ------
        ValueError
            Download repository not recognized.
        """

        # data_dir = kwargs.get('data_dir', None)
        # repo     = kwargs.get('repo', None)

        self._repo = sas_cfg.get_setting('repo')
        _logger.debug(f'repo from config: {self._repo}')
        os.makedirs(self._local_path, exist_ok=True)

        filename = os.path.join(self._local_path,self._filename)

        if not os.path.exists(filename):
            # File does not exist.
            _logger.debug(f'{filename} not found. Will download.')
        elif overwrite:
            # File exists and overwrite = True.
            _logger.debug(f'Removing {filename}. Will download.')
            os.remove(filename)
        else:
            # File exists and overwrite = False.
            _logger.info(f'Existing file found: {filename}. Will not download.')
            return

        # Function for downloading XMM data files.
        dl_data(self._obsid,
                self.obs_dir,
                level          = 'PPS',
                overwrite      = False,
                repo           = self._repo,
                # proprietary      = kwargs.get('proprietary', False),
                # credentials_file = kwargs.get('credentials_file', None),
                # encryption_key   = kwargs.get('encryption_key', None),
                PPS_subset   = True,
                filename     = self._filename,)

        self._local = True

        return


class _EPICPPSInst:
    """
    Special class for each EPIC instrument.

    Parameters
    ----------
    event_list : str
        Event list filename.
    fits_image : str
        FITS image filename.
    light_curve : str
        Light curve filename.
    unsch_event_list : str, optional
        If present, the event list filename for unscheduled observations, 
        by default None.
    inst : str, optional
        Which instrument this is for; 'M1', 'M2', or 'PN', by default None
    obsid : str, optional
        The Obs ID, by default None
    """

    def __init__(self,event_list,
                 fits_image,
                 light_curve,
                 unsch_event_list,
                 inst=None,
                 obsid=None):

        self._inst_id    = inst
        self._obsid      = obsid
        if event_list:
            self.Event_List  = _EPICPPSFile(event_list)
        if fits_image:
            self.FITS_Image  = _EPICPPSFile(fits_image)
        if light_curve:
            self.Light_Curve = _EPICPPSFile(light_curve)
        if unsch_event_list:
            self.Unscheduled_Event_List = _EPICPPSFile(unsch_event_list)

    def __repr__(self):
        return (f"<EPIC Instrument Files ObsID={self._obsid}, Inst={self._inst_id}>")


class PPSFiles(_Base):
    """
    Class for handling XMM PPS files for a single Obs ID.

    Parameters
    ----------
    obsid : str or int
        The 10 digit Observation ID.
    data_dir : str, optional
        Data directory. Defaults to the current directory or set by 
        sas_config file.

    Attributes
    ----------
    Summary_File : str
        The name of the HTML summary file.
    Attitude_File : str
        The name of the attitude file.
    Calind_File : str
        The name of the calibration index file.
    EPIC_Event_Lists : list
        A list of the EPIC event list files.
    EPIC_Images : list
        A list of the EPIC FITS image files.
    EPIC_Source_List : str
        The name of the EPIC source list file.
    EPIC_Light_Curves : list
        A list of the EPIC light curve files.
    RGS_Event_Lists : list
        A list of the RGS event list files.
    RGS_Spectra : list
        A list of the RGS spectra files.
    Core_Files : list
        A list of the core PPS files.
    All_Files : list
        A list of all PPS files for this Obs ID.
    AWS_S3_Path : str
        The path to the PPS directory of the HEASARC's AWS S3 archive for this 
        Obs ID.
    obsid : str
        The Obs ID for the current data.
    data_dir : str
        The top level directory for data from multiple Obs IDs.
    obs_dir : str
        The top level directory for data for a single Obs ID. By default, 
        obs_dir = data_dir/obsid.
    odf_dir : str
        The directory containing the ODF files for a single Obs ID. By default,
        odf_dir = obs_dir/ODF.
    pps_dir : str
        The directory containing the PPS files for a single Obs ID. By default,
        pps_dir = obs_dir/PPS.
    work_dir : str
        The directory containing the files generated by running SAS tasks on a 
        single Obs ID. By default, work_dir = obs_dir/work.
    sas_odf : str
        The path to the *SUM.SAS file created by running 'odfingest' on the ODF 
        files for a single Obs ID. By default is located in the work_dir.
    ccf_cif : str
        The path to the calibration index file (ccf.cif) created by running 
        'cifbuild' for a single Obs ID. By default is located in the work_dir.
    
    Other Parameters
    ----------------
    logfilename : str, optional
        Name of log file where all output will be written. Overrides 
        default log file names. Defaults to either {obsid}.log or 
        {taskname}.log.
    tasklogdir : str, optional
        Directory for log files. Overrides default log directory. Defaults 
        to work_dir.
    output_to_terminal : bool, optional
        Whether to print log output to the terminal.
        Defaults to True.
    output_to_file : bool, optional
        Whether to write log output to a file.
        Defaults to False.
    """
    def __init__(self, obsid, 
                 data_dir    = None,
                 logfilename = None,
                 tasklogdir  = None,
                 output_to_terminal = True,
                 output_to_file     = False):
        """
        Instantiation method for PPSFiles.
        """

        _Base.__init__(self, obsid, 
                       data_dir    = data_dir,
                       logfilename = logfilename,
                       tasklogdir  = tasklogdir,
                       output_to_terminal = output_to_terminal,
                       output_to_file     = output_to_file)

        self._pps_dir_exists = os.path.exists(self.pps_dir)
        self._get_all_PPS_filenames()

        # --- Single Files ---
        self._summary_file     = self._get_single_file(self.get_PPS_filenames_with_pattern, self._file_patterns['main_summary'], 'summary_file')
        self._attitude_file    = self._get_single_file(self.get_PPS_product_filenames, self.PPS_Products.OBS['ATTTSR_FIT'], 'attitude_file')
        self._calind_file      = self._get_single_file(self.get_PPS_product_filenames, self.PPS_Products.OBS['CALIND_FIT'], 'calind_file')
        self._epic_source_list = self._get_single_file(self.get_PPS_product_filenames, self.PPS_Products.EPIC['OBSMLI_FIT'], 'epic_source_list')

        # --- File Lists ---
        self._epic_event_lists  = self._get_file_list(self.get_PPS_filenames_with_pattern, self._file_patterns['EPIC_event_lists'])
        self._epic_images       = self._get_file_list(self.get_PPS_filenames_with_pattern, self._file_patterns['EPIC_images'])
        self._rgs_event_lists   = self._get_file_list(self.get_PPS_filenames_with_pattern, self._file_patterns['RGS_event_lists'])
        self._rgs_spectra       = self._get_file_list(self.get_PPS_filenames_with_pattern, self._file_patterns['RGS_spectra'])
        self._epic_light_curves = self._get_file_list(self.get_PPS_product_filenames, self.PPS_Products.EPIC['FBKTSR_FIT'])

        file_exts = {'fits'  : '(FIT|FTZ)',
                     'png'   : 'PNG',
                     'html'  : 'HTM',
                     'pdf'   : 'PDF',
                     'ascii' : '(ASC|ASZ)'}

        self.Files       = type('file_lists', (), {})()
        self.Files.all   = self._PPS_file_list
        for key, value in file_exts.items():
            flist = self.get_PPS_filenames_with_pattern(rf'^.*\.{value}$')
            setattr(self.Files, key, flist)

        self.MOS1 = self._create_epic_inst('M1')
        self.MOS2 = self._create_epic_inst('M2')
        self.PN   = self._create_epic_inst('PN')

        self._core_files = []

        self._core_files.extend([self.Summary_File])
        self._core_files.extend([self.Attitude_File])
        self._core_files.extend([self.Calind_File])
        self._core_files.extend(self.EPIC_Event_Lists)
        self._core_files.extend(self.EPIC_Images)
        self._core_files.extend([self.EPIC_Source_List])
        self._core_files.extend(self.EPIC_Light_Curves)
        self._core_files.extend(self.RGS_Event_Lists)
        self._core_files.extend(self.RGS_Spectra)

        self._aw3_path   = os.path.join('s3://nasa-heasarc/xmm/data/rev0/',self._obsid,'PPS')

        if not os.path.exists(self.work_dir):
            os.makedirs(self.work_dir, exist_ok=True)
        _logger.debug(f'Changing to {self.work_dir}')
        os.chdir(self.work_dir)

    @property
    def Summary_File(self):
        """The name of the HTML summary file."""
        return self._summary_file

    @property
    def Attitude_File(self):
        """The name of the attitude file."""
        return self._attitude_file

    @property
    def Calind_File(self):
        """The name of the calibration index file."""
        return self._calind_file

    @property
    def EPIC_Event_Lists(self):
        """A list of the EPIC event list files."""
        return self._epic_event_lists

    @property
    def EPIC_Images(self):
        """A list of the EPIC FITS image files."""
        return self._epic_images

    @property
    def EPIC_Source_List(self):
        """The name of the EPIC source list file."""
        return self._epic_source_list

    @property
    def EPIC_Light_Curves(self):
        """A list of the EPIC light curve files."""
        return self._epic_light_curves

    @property
    def RGS_Event_Lists(self):
        """A list of the RGS event list files."""
        return self._rgs_event_lists

    @property
    def RGS_Spectra(self):
        """A list of the RGS spectra files."""
        return self._rgs_spectra

    @property
    def Core_Files(self):
        """A list of the core PPS files."""
        return self._core_files

    @property
    def All_Files(self):
        """A list of all PPS files for this Obs ID."""
        return self._PPS_file_list

    @property
    def AWS_S3_Path(self):
        """The path to the PPS directory of the HEASARC's AWS S3 archive for 
        this Obs ID."""
        return self._aw3_path

    def get_AWS_file_path(self,filename):
        """
        Takes as input either a single PPS filename or a list of filenames and 
        returns the filenames with the path to the HEASARC's AWS S3 bucket. 
        Can be used to access file directly.

        Parameters
        ----------
        filename : str | list
            A sinlge PPS filename or a list of filenames.

        Returns
        -------
        str | list
            The filenames with the path to the HEASARC's AWS S3 bucket.

        Examples
        --------
        This returns a list of links to all EPIC light curve files.

        >>>obsid = '0123700101'
        >>>mypps = pysas.PPSFiles(obsid)
        >>>filelinks = mypps.get_AWS_file_path(mypps.EPIC_Light_Curves)
        """

        if isinstance(filename,str):
            filepath = os.path.join(self.AWS_S3_Path,filename)
        elif isinstance(filename,list):
            filepath = []
            for file in filename:
                filepath.append(os.path.join(self.AWS_S3_Path,file))

        return filepath
    
    def get_local_file_path(self,filename):

        filepath = os.path.join(self.pps_dir,filename)

        if not os.path.exists(filepath):
            print(f'Warning: The file {filepath} does not exitst! \nTry downloading it.')

        return filepath

    def Download_All_Files(self, **kwargs):
        """
        This handles preliminary setup for downloading PPS data files, then 
        calls download_data from sasutils. Will silently overwrite existing PPS
        files unless overwrite = False.

        Parameters
        ----------
        **kwargs
            Additional keyword arguments: 'data_dir', 'repo', 'proprietary', 
            'credentials_file', 'encryption_key'
        
        Raises
        ------
        ValueError
            Download repository not recognized.
        """

        data_dir = kwargs.get('data_dir', None)
        repo     = kwargs.get('repo', None)

        if repo: 
            self._set_repo(repo)
        if data_dir:
            self._data_dir._make_dir(data_dir)
        self._create_obs_sub_dirs()

        _logger.info(f'Changing to {self.obs_dir}')
        os.chdir(self.obs_dir)

        shutil.rmtree(self.pps_dir)
        os.makedirs(self.pps_dir, exist_ok=True)
  
        _logger.info(f'Will download PPS data for Obs ID {self._obsid}.')
        # Function for downloading XMM data files.
        dl_data(self._obsid,
                self.obs_dir,
                level          = 'PPS',
                overwrite      = False,
                repo           = self.repo,
                proprietary      = kwargs.get('proprietary', False),
                credentials_file = kwargs.get('credentials_file', None),
                encryption_key   = kwargs.get('encryption_key', None),
                **kwargs)

        _logger.info(f'Changing to {self.work_dir}')
        os.chdir(self.work_dir)
            
        return

    def Download_Core_Files(self, overwrite: bool = False, **kwargs):
        """
        This handles preliminary setup for downloading the core PPS data files, 
        then calls download_data from sasutils. If PPS files are present then 
        will not download the files again, unless overwrite=True.

        The list of files that will be downloaded is stored in the class level 
        attribute 'Core_Files'.

        Parameters
        ----------
        overwrite : bool, optional
            If True will force overwrite of data if obsid data already exists 
            in 'data_dir/obsid'. 
            Defaults to False.
        **kwargs
            Additional keyword arguments: 'data_dir', 'repo', 'proprietary', 
            'credentials_file', 'encryption_key'
        
        Raises
        ------
        ValueError
            Download repository not recognized.
        """

        self.MOS1.Event_List._local = True
        self.MOS1.FITS_Image._local = True
        self.MOS1.Light_Curve._local = True

        self.MOS2.Event_List._local = True
        self.MOS2.FITS_Image._local = True
        self.MOS2.Light_Curve._local = True

        self.PN.Event_List._local = True
        self.PN.FITS_Image._local = True
        self.PN.Light_Curve._local = True

        self.Download_Files(self._core_files,overwrite = overwrite,**kwargs)

        return
    
    def Download_Files(self,files:str|list,overwrite:bool=False,**kwargs):
        """
        This handles preliminary setup for downloading PPS data files, then 
        calls download_data from sasutils. If PPS files are present then will 
        not download the files again, unless overwrite=True.

        Parameters
        ----------
        files : str | list
            The filename or list of filenames to download.
        overwrite : bool, optional
            If True will force overwrite of data if obsid data already exists 
            in 'data_dir/obsid'. 
            Defaults to False.
        **kwargs
            Additional keyword arguments: 'data_dir', 'repo', 'proprietary', 
            'credentials_file', 'encryption_key'
        
        Raises
        ------
        ValueError
            Download repository not recognized.
        """

        data_dir = kwargs.get('data_dir', None)
        repo     = kwargs.get('repo', None)

        if repo: 
            self._set_repo(repo)
        if data_dir:
            self._data_dir._make_dir(data_dir)
        self._create_obs_sub_dirs()
        _logger.info(f'Changing to {self.pps_dir}')
        os.chdir(self.pps_dir)

        if isinstance(files,str):
            files = [os.path.basename(files)]
        elif isinstance(files,list):
            files = [os.path.basename(f) for f in files]

        if overwrite:
            for file in files:
                os.remove(file)

        current_files = [f for f in os.listdir(self.pps_dir)]

        if len(current_files) > 0:
            files = list(set(files) - set(current_files))

        if len(files) > 0:
            _logger.info(f'Will download {len(files)} PPS files for Obs ID {self._obsid}.')
            # Function for downloading XMM data files.
            dl_data(self._obsid,
                    self.obs_dir,
                    level          = 'PPS',
                    overwrite      = False,
                    repo           = self.repo,
                    proprietary      = kwargs.get('proprietary', False),
                    credentials_file = kwargs.get('credentials_file', None),
                    encryption_key   = kwargs.get('encryption_key', None),
                    PPS_subset   = True,
                    filename     = files,
                    **kwargs)
        else:
            _logger.info(f'Requested files already present. Will not download again.')

        _logger.info(f'Changing to {self.work_dir}')
        os.chdir(self.work_dir)

        return
    
    def show_PPS_filename_help(self, filename = None):

        from textwrap import dedent

        general_comment = dedent("""
        PPS files have the following convention for their names:

        POOOOOOOOOODDZEEETTTTTTSXXX.FFF

        (Now with spaces to show the different parts.)

        P OOOOOOOOOO DD Z EEE TTTTTT S XXX.FFF

        P          : All PPS filenames start with a "P"
        OOOOOOOOOO : 10 digit Obs ID
        DD         : Instrument/Product Identifier
        Z          : Exposure Flag
        EEE        : Exposure Number
        TTTTTT     : File/Product Type
        S          : Data Subset Number/Character
        XXX        : Source Number/Slew Step Number
        FFF        : File Format

        The Instrument/Product Identifier (`DD`) can take the values:

        M1 : EPIC MOS 1 Camera
        M2 : EPIC MOS 2 Camera
        PN : EPIC PN Camera
        EP : Combined EPIC Product
        R1 : RGS 1 Camera
        R2 : RGS 2 Camera
        RG : Combined RGS Product
        OM : Optical Monitor
        CA : Catalogue Cross-Correlation File
        OB : General Observation/Summary File

        The Exposure Flag (`Z`) can take the values:

        S : Scheduled Exposure
        U : Unscheduled Exposure
        X : File Not an Exposure (General File)

        The File or Product Type (`TTTTTT`) can have a number of values. We will not 
        list them all here (there are > 50!), but we will note a few important ones.

        MIEVLI : EPIC MOS Event List
        PIEVLI : EPIC PN Event List
        IMAGE_ : EPIC Image File
        EVENLI : RGS Event List
        SRSPEC : RGS Spectra File
        SUMMAR : Observation Summary File
        ATTTSR : Spacecraft Attitude File
        CALIND : Calibration Index File

        The possible values for the data subset number or character (`S`) and 
        the source number or slew number (`XXX`) depend on the PPS product. 

        The files can be in the following formats:

        FIT : FITS File
        FTZ : Gzipped FITS File
        HTM : HTML File
        PNG : PNG File
        PDF : PDF File
        ASZ : Gzipped ASCII File
        ASC : ASCII File
        """)

        if filename is None:
            print(general_comment)
            return
        elif len(filename) != 31:
            print(f'The file {filename} has no description.')
            return

        _obsid      = filename[1:11]   # OOOOOOOOOO
        _inst_id    = filename[11:13]  # DD
        _exp_flag   = filename[13:14]  # Z
        _exp_num    = filename[14:17]  # EEE
        _prod_type  = filename[17:23]  # TTTTTT
        _subset_num = filename[23:24]  # S
        _source_num = filename[24:27]  # XXX
        _format     = filename[28:]    # FFF

        if _format == 'FTZ':
            prod_id = _prod_type + '_FIT'
        else:
            prod_id = _prod_type + _format

        if _inst_id == 'M1' or \
           _inst_id == 'M2' or \
           _inst_id == 'PN' or \
           _inst_id == 'EP':
            prod_dict = self.PPS_Products.EPIC[prod_id]
        elif _inst_id == 'R1' or \
             _inst_id == 'R2' or \
             _inst_id == 'RG':
            prod_dict = self.PPS_Products.RGS[prod_id]
        elif _inst_id == 'OM':
            prod_dict = self.PPS_Products.OM[prod_id]
        elif _inst_id == 'OB':
            prod_dict = self.PPS_Products.OBS[prod_id]

        inst_dict = {'M1' : 'MOS 1',
                     'M2' : 'MOS 2',
                     'PN' : 'PN',
                     'EP' : 'Combined EPIC',
                     'R1' : 'RGS 1',
                     'R2' : 'RGS 2',
                     'RG' : 'Combined RGS',
                     'OM' : 'Optical Monitor',
                     'CA' : 'Catalogue Cross-Correlation File',
                     'OB' : 'General Observation File'}
        file_dict = {'FIT' : 'FITS File',
                     'FTZ' : 'Gzipped FITS File',
                     'HTM' : 'HTML File',
                     'PNG' : 'PNG File',
                     'PDF' : 'PDF File',
                     'ASZ' : 'Gzipped ASCII File',
                     'ASC' : 'ASCII File',}

        print(f'Filename: {filename}')
        print(f'    Instrument : {inst_dict[_inst_id]}')
        if _exp_flag == 'S':
            print(f'    Exposure   : Scheduled')
        elif _exp_flag == 'U':
            print(f'    Exposure   : Unscheduled')
        elif _exp_flag == 'X':
            print(f'    Exposure   : N/A')
        print(f'    Exposure # : {_exp_num}')
        print(f'    File Type  : {file_dict[_format]}')
        print(f'    Description: {prod_dict["Description"]}')

        return
    
    def _show_class_help(self):

        from textwrap import dedent

        general_comment = dedent(f"""
        The PPSFiles class retrieves the filenames of all PPS files associated 
        with the Observation ID provided by the user. It then finds the names of 
        the more important PPS files and stores them in class attributes.

        Important individual filenames are stored in the following attributes:

        - Summary_File
            The name of the main PPS summary file in HTML format.
        - Attitude_File
            The name of the attitude (position and pointing) file.
        - Calind_File
            The name of the calibration index file (ccf.cif).
        - EPIC_Source_List
            The name of the file containing all sources identified by the EPIC 
            cameras.

        Important groups of filenames are stored in lists in the following attributes:

        - EPIC_Event_Lists
            The names of all event list files from the EPIC cameras.
        - EPIC_Images
            The names of all FITS image files from the EPIC cameras.
        - EPIC_Light_Curves
            The names of all background light curve files from the EPIC cameras.
        - RGS_Event_Lists
            The names of all event list files from the RGS cameras.
        - RGS_Spectra
            The names of all spectra files from the RGS cameras.
        - All_Files
            A list of all PPS files for this Obs ID.

        The names of all of the most important files are combined into a single 
        list.

        - Core_Files
            A list of the core PPS files.
        
        {self.obsid}. 
        """)

        print(general_comment)

        return
    
    def _create_epic_inst(self, inst: str):
        """
        Helper method to fetch filenames and initialize an _EPICPPSInst object 
        for a specific instrument ('M1', 'M2', 'PN').

        Parameters
        ----------
        inst : str
            Instrument identifier: 'M1', 'M2', or 'PN'

        Returns
        -------
        _EPICPPSInst
            A special class for each EPIC instrument.
        """
        # Dynamically build the regex patterns using f-strings
        evnt_lst = self.get_PPS_filenames_with_pattern(rf'^.*{inst}.*S\d{{3}}.*\.FTZ$', list_of_files=self.EPIC_Event_Lists)
        image    = self.get_PPS_filenames_with_pattern(rf'^.*{inst}.*8\d{{3}}\.FTZ$', list_of_files=self.EPIC_Images)
        lght_crv = self.get_PPS_filenames_with_pattern(rf'^.*{inst}.*\.FTZ$', list_of_files=self.EPIC_Light_Curves)
        unsch_ev = self.get_PPS_filenames_with_pattern(rf'^.*{inst}.*U\d{{3}}.*\.FTZ$', list_of_files=self.EPIC_Event_Lists)
        
        if evnt_lst:
            evnt_lst = os.path.join(self.pps_dir, evnt_lst[0])
        else:
            evnt_lst = ''
        if image:
            image = os.path.join(self.pps_dir, image[0])
        else:
            image = ''
        if lght_crv:
            lght_crv = os.path.join(self.pps_dir, lght_crv[0])
        else:
            lght_crv = ''
        if unsch_ev:
            unsch_ev = os.path.join(self.pps_dir, unsch_ev[0])
        else:
            unsch_ev = ''

        # In the case where there is not a scheduled event list, but there is an 
        # unscheduled event list
        if unsch_ev and not evnt_lst:
            evnt_lst = unsch_ev
            unsch_ev = ''

        # Return the instantiated object
        return _EPICPPSInst(evnt_lst,image,lght_crv,unsch_ev,inst=inst,obsid=self._obsid)

    def _get_single_file(self, method, arg, log_name):
        """
        Helper to fetch a single filename and return the first match.

        Parameters
        ----------
        method : function
            Function to use to return list of filenames. Allowed options are: 
            'get_PPS_filenames_with_pattern' or 'get_PPS_product_filenames'.
        arg : str | dict
            The input argument for the method passed in.
        log_name : str
            The type of file. Only used for debugging.

        Returns
        -------
        str
            The filename returned by the method passed in.
        """
        files = method(arg)
        file_path = files[0] if files else None
        _logger.debug(f'{log_name}: {file_path}')
        return file_path

    def _get_file_list(self, method, arg):
        """
        Helper to fetch a list of file names, sort them.

        Parameters
        ----------
        method : function
            Function to use to return list of filenames. Allowed options are: 
            'get_PPS_filenames_with_pattern' or 'get_PPS_product_filenames'.
        arg : str | dict
            The input argument for the method passed in.

        Returns
        -------
        list
            List of filenames.
        """
        files = method(arg)
        if files:
            files.sort()
        for f in files:
            _logger.debug(f' >{f}')
        return files







