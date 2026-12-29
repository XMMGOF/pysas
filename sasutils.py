# ESA (C) 2000-2024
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
# sasutils.py

"""
Utility functions specific to SAS or pySAS.
"""

# Standard library imports
import os, sys, subprocess, shutil, tarfile, gzip, time, platform
from pathlib import Path
import re, glob
from shutil import copytree
import json
import importlib.resources as resources
#from s3fs import S3FileSystem

# Third party imports
import numpy as np
from astroquery.esa.xmm_newton import XMMNewton
from astroquery.heasarc import Heasarc
from astropy.units import Quantity
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.utils.exceptions import AstropyWarning
from regions import PixCoord, Region

# Local application imports
from pysas import sas_cfg
from pysas.logger import _logger

def download_data(obsid: str,
                  obs_dir: str,
                  level: str = 'ODF',
                  repo: str  = 'esa',
                  overwrite: bool = True,
                  encryption_key: str   = None,
                  proprietary: bool     = False,
                  credentials_file: str = None,
                  PPS_subset: bool  = False,
                  instname: str     = None,
                  expflag: str      = None,
                  expno: str        = None,
                  product_type: str = None,
                  datasubsetno: str = None,
                  sourceno: str     = None,
                  extension: str    = None,
                  filename: str     = None,
                  **kwargs):
    """
    Not intended to be used by the end user. Internal use only. Use 
    obsid.download_ODF_data(), obsid.download_PPS_data(), 
    or obsid.download_ALL_data() instead.

    Downloads, or copies, data from chosen repository. 

    Will silently overwrite any preexisting data files and remove any existing
    pipeline products. Will create directory structure in 'obs_dir' for odf.

    Only the download_data functions in ObsID will check for preexisting files.

    Parameters
    ----------
    obsid : str
        Obs ID in string format.
    obs_dir : str
        Path to the observation directory where the data will be downloaded. 
        Automatically creates any needed subdirectories. obs_dir MUST exist.
    level : str, optional
        Level of data products to download. Allowed values are 'ODF', 'PPS', or
        'ALL', by default 'ODF'.
    repo : str, optional
        Which repository to use to download data. Not case sensitive. 
        Allowed values are 'esa','xsa','heasarc','nasa','sciserver','fornax', 
        or 'aws', by default 'esa'.
    overwrite : bool, optional
        Will only check if obs_dir exists, by default True.
    encryption_key : str, optional
        Encryption key for proprietary data, a string 32 characters long. 
        -OR- path to file containing ONLY the encryption key, by default None.
    proprietary : bool, optional
        Flag for downloading proprietary data from the XSA at ESA, 
        by default False.
    credentials_file : str, optional
        Path and filename of file containing XSA username and password. For 
        proprietary data only. (If not given then astroquery will ask user 
        for username and password.) 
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
        If the exact PPS file name is known (no wildcards), then this can be 
        used to download a single PPS file.
        Defaults to None.
    **kwargs
        Additional keyword arguments passed through to underlying download 
        handler (Astroquery).

    Raises
    ------
    Exception
        File {odftar} extension not recognized.
    Exception
        tar file extraction failed.
    Exception
        Obs ID {obsid} not found in the XMM archive!
    Exception
        File download failed!
    Exception
        Multiple possible encryption key files.
    Exception
        File decryption failed. No encryption file found.
    Exception
        File decryption failed. No encryption key found.
    Exception
        File decryption failed.
    """

    cwd = os.getcwd()

    path_obj = Path(obs_dir)
    data_dir = str(path_obj.parent)
    os.chdir(data_dir)
    _logger.debug(f'Changed to directory: {data_dir}')

    # Set directories for the observation, odf, and working
    alt_obs_dir = os.path.join(data_dir,obsid)
    odf_dir = os.path.join(obs_dir,'ODF')
    pps_dir = os.path.join(obs_dir,'PPS')
    _logger.debug(f'data_dir: {data_dir}')
    _logger.debug(f'obs_dir: {obs_dir}')
    _logger.debug(f'odf_dir: {odf_dir}')
    _logger.debug(f'pps_dir: {pps_dir}')

    # Checks if obs_dir exists. Removes it if overwrite=True.
    if os.path.exists(obs_dir) and overwrite:
        _logger.info(f'Removing existing directory {obs_dir} ...')
        shutil.rmtree(obs_dir)
    
    # Creates obs_dir to move or unpack observation files and makes subdirectories.
    if not os.path.exists(obs_dir):
        _logger.info(f'Creating observation directory {obs_dir} ...')
        os.mkdir(obs_dir)

    if filename:
        PPS_subset = True
        if isinstance(filename,str):
            filename = [filename]

    repo = repo.lower()

    _logger.debug(f'repo: {repo}')

    match repo:
        case 'esa' | 'xsa':
            _logger.info(f'Requesting Obs ID = {obsid} from ESA XMM-Newton Science Archive\n')
            _logger.info(f'Changed directory to {obs_dir}')
            os.chdir(obs_dir)
            # If a filename was provided then convert it into inputs for astroquery.
            if filename:
                if not os.path.exists(pps_dir): os.mkdir(pps_dir)
                _logger.info(f'Changed directory to {pps_dir}')
                os.chdir(pps_dir)
                for file in filename:
                    kwargs['instname']     = file[11:13]
                    kwargs['expflag']      = file[13]
                    kwargs['expno']        = file[14:17]
                    kwargs['name']         = file[17:23]
                    kwargs['datasubsetno'] = file[23]
                    kwargs['sourceno']     = file[24:27]
                    kwargs['extension']    = file[-3:]
                    _logger.debug(f'Requesting file: {file}')
                    if proprietary: _logger.debug('Requesting proprietary data.')
                    XMMNewton.download_data(obsid, level='PPS',
                                            prop=proprietary,
                                            credentials_file=credentials_file,
                                            **kwargs)
            elif PPS_subset:
                if not os.path.exists(pps_dir): os.mkdir(pps_dir)
                _logger.info(f'Changed directory to {pps_dir}')
                os.chdir(pps_dir)
                # Take care of the optional inputs.
                if instname:     kwargs['instname']     = instname
                if expflag:      kwargs['expflag']      = expflag
                if expno:        kwargs['expno']        = expno
                if product_type: kwargs['name']         = product_type
                if datasubsetno: kwargs['datasubsetno'] = datasubsetno
                if sourceno:     kwargs['sourceno']     = sourceno
                if extension:    kwargs['extension']    = extension
                
                _logger.debug(f'Requesting subset of PPS data.')
                _logger.debug(f'instname     : {instname}')
                _logger.debug(f'expflag      : {expflag}')
                _logger.debug(f'expno        : {expno}')
                _logger.debug(f'product_type : {product_type}')
                _logger.debug(f'datasubsetno : {datasubsetno}')
                _logger.debug(f'sourceno     : {sourceno}')
                _logger.debug(f'extension    : {extension}')
                if proprietary: _logger.debug('Requesting proprietary data.')
                XMMNewton.download_data(obsid, level='PPS',
                                        prop=proprietary,
                                        credentials_file=credentials_file,
                                        **kwargs)
                # if PPS_subset:
                #     _logger.debug('PPS subset, moving files into PPS directory.')
                #     if not os.path.exists(pps_dir): os.mkdir(pps_dir)
                #     files = glob.glob(obs_dir+'/*.*')
                #     for file in files:
                #         file_name = os.path.basename(file)
                #         shutil.copy(file, os.path.join(pps_dir,file_name))
            else:
                if level == 'ALL':
                    level = ['ODF','PPS']
                else:
                    level = [level]
                for levl in level:
                    os.chdir(obs_dir)
                    _logger.debug(f'Changed directory to {obs_dir}')
                    # Download the obsid from ESA, using astroquery
                    _logger.info(f'Downloading {obsid}, level {levl} into {obs_dir}')
                    if proprietary: _logger.debug('Requesting proprietary data.')
                    XMMNewton.download_data(obsid,
                                            level = levl,
                                            prop  = proprietary,
                                            credentials_file = credentials_file,
                                            **kwargs)
                    if levl == 'ODF':
                        os.makedirs(odf_dir, exist_ok=True)
                    # Check that the tar.gz file has been downloaded
                    odftar = glob.glob(obs_dir+f'/{obsid}'+'*')[0]
                    try:
                        os.path.exists(odftar)
                        _logger.info(f'{odftar} found.') 
                    except FileExistsError:
                        _logger.error(f'File {odftar} is not present. Not downloaded?')
                        sys.exit(1)

                    tarextension = os.path.splitext(odftar)[1]
                    if tarextension == '.gz': tar_mode = 'r:gz'
                    elif tarextension == '.tar': tar_mode = 'r'
                    else:
                        _logger.error(f'File {odftar} extension not recognized.')
                        raise Exception(f'File {odftar} extension not recognized.')

                    # Untars the obsid.tar.gz file
                    _logger.info(f'Unpacking {odftar} ...')

                    try:
                        with tarfile.open(odftar,tar_mode) as tar:
                            if levl == 'ODF':
                                os.chdir(odf_dir)
                                _logger.debug(f'Changed directory to {odf_dir}')
                                tar.extractall(path=odf_dir)
                            elif levl == 'PPS':
                                tar.extractall(path=data_dir)
                                if os.path.exists(pps_dir):
                                    copytree('pps','PPS', dirs_exist_ok=True)
                                    shutil.rmtree('pps')
                                else:
                                    os.chdir(obs_dir)
                                    _logger.debug(f'Changed directory to {obs_dir}')
                                    if os.path.exists('pps'):
                                        os.rename('pps','PPS')
                        os.remove(odftar)
                        _logger.info(f'{odftar} extracted successfully!')
                        _logger.info(f'{odftar} removed')
                    except tarfile.ExtractError:
                        _logger.error('tar file extraction failed.')
                        raise Exception('tar file extraction failed.')
        case 'heasarc' | 'nasa' | 'sciserver' | 'fornax' | 'aws':
            download_location = obs_dir
            on_host = '...'
            data_source_key = 'access_url'
            if repo == 'sciserver': 
                on_host = 'on SciServer ...'
                data_source_key = 'sciserver'
            if repo == 'aws': 
                on_host = 'on AWS ...'
                data_source_key = 'aws'
            if repo == 'fornax':
                on_host = 'on Fornax ...'
                repo = 'aws'
                _logger.debug(f'repo changed to {repo}.')
                data_source_key = 'aws'
            if repo == 'nasa':
                repo = 'heasarc'
                _logger.debug(f'repo changed to {repo}.')

            # This is to fix a bug between how astroquery requests data from 
            # the HEASARC vs. AWS (Fornax)
            if repo == 'heasarc':
                _logger.debug(f'Setting download location to: {data_dir}')
                download_location = data_dir
            
            # Copies data into personal storage space.
            _logger.info(f'Requesting XMM-Newton Obs ID = {obsid} from the HEASARC {on_host}')
            _logger.info(f'Changed directory to {obs_dir}')
            os.chdir(obs_dir)
        
            if level in ['ALL','ODF','PPS','4XMM','om_mosaic'] and not PPS_subset:
                _logger.info(f'Downloading {obsid}, level {level}')
                query = """SELECT * FROM xmmmaster WHERE obsid='{0}'""".format(obsid)
                tab = Heasarc.query_tap(query).to_table()
                if len(tab) == 0:
                    _logger.error(f'Obs ID {obsid} not found in the XMM archive!')
                    raise Exception(f'Obs ID {obsid} not found in the XMM archive!')
                if level == 'ALL':
                    for lvl in ['ODF','PPS']:
                        data_source = Heasarc.locate_data(tab, catalog_name='xmmmaster')
                        data_source[data_source_key] = data_source[data_source_key]+lvl
                        Heasarc.download_data(data_source,host=repo,location=download_location)
                else:
                    data_source = Heasarc.locate_data(tab, catalog_name='xmmmaster')
                    data_source[data_source_key] = data_source[data_source_key]+level
                    Heasarc.download_data(data_source,host=repo,location=download_location)
                if Path(alt_obs_dir).resolve() != Path(obs_dir).resolve():
                    os.chdir(data_dir)
                    for lvl in ['ODF','PPS']:
                        arch_dir = os.path.join(alt_obs_dir,lvl)
                        if os.path.exists(arch_dir):
                            old_dir = Path(arch_dir)
                            new_dir = os.path.join(obs_dir,lvl)
                            if os.path.exists(new_dir):
                                shutil.rmtree(new_dir)
                            old_dir.rename(new_dir)
                    os.chdir(obs_dir)

            if PPS_subset or filename:
                # Only if PPS_subset = True or a single file name is passed in.
                if not os.path.exists(pps_dir):
                    _logger.debug('Creating PPS sub-directory.')
                    os.mkdir(pps_dir)
                _logger.info(f'Changed directory to {pps_dir}')
                os.chdir(pps_dir)
                match repo:
                # If downloading a subset of PPS files instead of *all* PPS files for now
                # we have to download from the HEASARC. We are still working on how to request
                # specific files from a AWS s3 bucket. RT - 10/10/25
                    case 'heasarc' | 'nasa' | 'fornax' | 'aws':
                        # wget options:
                        # -nH: No host directories, removes 'heasarc.gsfc.nasa.gov' from destination directory name
                        # -e robots=off: Executes the command 'robots=off' to allow searching
                        # --cut-dirs=6: Removes six levels from the destination directory name, i.e. /FTP/xmm/data/rev0/{obsid}/{level}/
                        # -np: No parent, prevents wget from going up levels to search
                        # --accept-regex 'file pattern': Looks for files matching 'file pattern'
                        if filename:
                            for file in filename:
                                # Single file, known name
                                _logger.info(f'Downloading {obsid}, level {level}, file {file}')
                                cmd = f'wget -nH -e robots=off --cut-dirs=6 -np -nc https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/{obsid}/PPS/{file}'
                                _logger.info(f'Using the command:\n{cmd}')
                                result = subprocess.run(cmd, shell=True, capture_output=True)
                                if result.returncode != 0:
                                    print(f'Problem downloading data!')
                                    print('Tried using the command:')
                                    print(cmd)
                                    _logger.error(f'File download failed!')
                                    raise Exception('File download failed!')
                        else:
                            # One or more files, unknown name(s)
                            _logger.debug('Generating PPS file name pattern.')
                            file_pattern = generate_PPS_pattern(obsid=obsid,instname=instname,
                                                                expflag=expflag,expno=expno,
                                                                product_type=product_type,
                                                                datasubsetno=datasubsetno,
                                                                sourceno=sourceno,extension=extension)
                            _logger.debug(f'PPS file name pattern: {file_pattern}')
                            # Replace "*" with ".*"
                            file_pattern = re.sub(r'\*', '.*', file_pattern)
                            _logger.info(f'Downloading {obsid}, level {level} using file pattern {file_pattern}')
                            cmd = f'wget -nH -e robots=off --cut-dirs=6 -np -r --accept-regex "{file_pattern}" https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/{obsid}/PPS/'
                            _logger.info(f'Using the command:\n{cmd}')
                            result = subprocess.run(cmd, shell=True, capture_output=True)
                            if result.returncode != 0:
                                error_message = """An error was encountered when downloading your data.
                                There are some known instances where wget returns an error, but all files have actually been downloaded.
                                Check to make sure all files have been downloaded."""
                                _logger.warning(error_message)
                                #print(f'Problem downloading data!')
                                #print('Tried using the command:')
                                #print(cmd)
                                #_logger.error(f'File download failed!')
                                #raise Exception('File download failed!')
                    case 'sciserver':
                        archive_data = f'/home/idies/workspace/headata/FTP/xmm/data/rev0//{obsid}/PPS'
                        if filename:
                            for file in filename:
                                archive_file = archive_data + f'/{file}'
                                shutil.copy(archive_file, os.path.join(pps_dir,file))
                        else:
                            file_pattern = generate_PPS_pattern(obsid=obsid,instname=instname,
                                                                expflag=expflag,expno=expno,
                                                                product_type=product_type,
                                                                datasubsetno=datasubsetno,
                                                                sourceno=sourceno,extension=extension)
                            _logger.debug(f'PPS file name pattern: {file_pattern}')
                            file_pattern = archive_data + f'/**/{file_pattern}'
                            _logger.debug(f'NEW PPS file name pattern: {file_pattern}')
                            archive_files = glob.glob(file_pattern, recursive=True)
                            if len(archive_files) == 0:
                                _logger.warning(f'No files of the pattern {file_pattern} found!')
                            for archive_file in archive_files:
                                file_name = os.path.basename(archive_file)
                                _logger.info(f'Copying file {file_name} from {archive_data} ...')
                                shutil.copy(archive_file, os.path.join(pps_dir,file_name))
                    #case 'fornax' | 'aws':
                        # current_s3 = S3FileSystem(anon=True)
                        # s3_uri = f's3://nasa-heasarc/xmm/data/rev0/{obsid}/{level}'
                        # all_files = current_s3.ls(s3_uri)
                        # file_names = []
                        # for file_path in all_files:
                        #     file_names.append(os.path.basename(file_path))
                        # filtered_list = fnmatch.filter(file_names, PPSfile)
                        #_logger.error(f'Downloading individual PPS files not supported yet {on_host}. You must download all PPS files.')
        case _:
            _logger.error(f'Repo {repo} not recognized!')
        
        # else:
        #     _logger.info(f'Copying data from {archive_data} ...')
        #     print(f'\nCopying data from {archive_data} ...')
        #     if levl == 'ODF':
        #         # Check if ALL ODF files already exist, if not copy the missing ones
        #         archive_tar_file = glob.glob(archive_data + f'/**/*.tar.gz', recursive=True)[0]
        #         odf_files = glob.glob(odf_dir + f'/**/*', recursive=True)
        #         if len(odf_files) > 0:
        #             missing_files = []
        #             odf_files_names = []
        #             for file in odf_files:
        #                 odf_files_names.append(os.path.basename(file))
        #             archive_files = glob.glob(archive_data + f'/**/*', recursive=True)
        #             for file in archive_files:
        #                 file_name = os.path.basename(file)
        #                 if file_name.endswith('.gz'):
        #                     if not file_name.endswith('.tar.gz'):
        #                         if file_name[:-3] not in odf_files_names:
        #                             missing_files.append(file)
        #                 else:
        #                     if file_name not in odf_files_names:
        #                         missing_files.append(file)
        #             for file in missing_files:
        #                 file_name = os.path.basename(file)
        #                 _logger.info(f'Copying file {file_name} from {archive_data} ...')
        #                 print(f'\nCopying file {file_name} from {archive_data} ...')
        #                 shutil.copy(file, os.path.join(odf_dir,file_name))
        #         else:
        #             tar_file_name = os.path.basename(archive_tar_file)
        #             shutil.copy(archive_tar_file, os.path.join(odf_dir,tar_file_name))
        #     else:
        #         shutil.copytree(archive_data,dest_dir,dirs_exist_ok=True)      

    # Check if data is encrypted. Decrypt the data.
    encrypted = glob.glob('**/*.gpg', recursive=True)
    if len(encrypted) > 0:
        _logger.info(f'Encrypted files found! Decrypting files!')

        # Checks for encryption key or file with key.
        # If no encryption key is given then go looking for a file.
        encryption_file = None
        if encryption_key == None:
            encryption_file = glob.glob(os.path.join(data_dir,f'*{obsid}*'))
            if len(encryption_file) == 0:
                encryption_file = glob.glob(os.path.join(data_dir,'*key*'))
            if len(encryption_file) > 1:
                _logger.error('Multiple possible encryption key files. Specify encryption key file.')
                raise Exception('Multiple possible encryption key files.')
            if len(encryption_file) == 0:
                encryption_file = 'None'
            if os.path.isfile(encryption_file[0]):
                _logger.info(f'File with encryption key found: {encryption_file}')
            else:
                _logger.error('File decryption failed. No encryption key found.')
                _logger.error(f'Regular file with the encryption key needs to be placed in: {data_dir}')
                raise Exception('File decryption failed. No encryption file found.')
        elif os.path.isfile(encryption_key):
            _logger.info(f'Ecryption key is in file: {encryption_key}')
            encryption_file = encryption_key
        if encryption_file is not None:
            _logger.info(f'Reading ecryption key from: {encryption_file}')
            with open(encryption_file) as f:
                lines = f.readlines()
                encryption_key = lines[0]
        if encryption_key == None:
            _logger.error('File decryption failed. No encryption key found.')
            _logger.error(f'No encryption key found in {encryption_file}')
            _logger.error(f'Regular file with the encryption key needs to be placed in: {data_dir}')
            raise Exception('File decryption failed. No encryption key found.')
        
            
        for file in encrypted:
            out_file = file[:-4]
            if os.path.exists(out_file):
                _logger.info(f'Already decrypted file found: {out_file}')
            else:
                _logger.info(f'Decrypting {file}')
                cmd = 'echo {0} | gpg --batch -o {1} --passphrase-fd 0 -d {2}'.format(encryption_key,out_file,file)
                result = subprocess.run(cmd, shell=True)
                if result.returncode != 0:
                    _logger.error(f'Problem decrypting {file}')
                    _logger.error(f'File decryption failed, key used {encryption_key}')
                    raise Exception('File decryption failed.')
                os.remove(file)
                _logger.info(f'{file} removed')
    else:
        _logger.info('No encrypted files found.')

    gzipfiles = glob.glob(odf_dir + f'/**/*.gz', recursive=True)
    if len(gzipfiles) > 0:
        _logger.info('Unpacking .gz files.')
        for file in gzipfiles:
            _logger.debug(f'Unpacking {file} ...')
            with gzip.open(f'{file}', 'rb') as f_in:
                out_file = file[:-3]
                with open(out_file, 'wb') as f_out:
                    shutil.copyfileobj(f_in, f_out)
            os.remove(file)
            _logger.debug(f'{file} removed')

    tarfiles = glob.glob(odf_dir + f'/**/*.tar', recursive=True)
    if len(tarfiles):
        _logger.info('Unpacking .tar files.')
        for file in glob.glob(odf_dir + f'/**/*.tar', recursive=True):
            _logger.debug(f'Unpacking {file} ...')
            with tarfile.open(file,"r") as tar:
                tar.extractall(path=odf_dir)
            os.remove(file)
            _logger.debug(f'{file} removed')

    tar2files = glob.glob(odf_dir + f'/**/*.TAR', recursive=True)
    if len(tar2files):
        _logger.info('Unpacking .TAR files.')
        for file in tar2files:
            _logger.debug(f'Unpacking {file} ...')
            with tarfile.open(file,"r") as tar:
                tar.extractall(path=odf_dir)
            os.remove(file)
            _logger.debug(f'{file} removed')

    ppssumhtml = 'P' + obsid + 'OBX000SUMMAR0000.HTM'
    ppssumhtmlfull = os.path.join(pps_dir, ppssumhtml)

    if os.path.exists(ppssumhtmlfull):
        ppssumhtmllink = 'file://' + ppssumhtmlfull
        _logger.info(f'PPS products can be found in {pps_dir}')
        print(f'\nPPS products can be found in {pps_dir}\n\nLink to Observation Summary html: {ppssumhtmllink}')

    _logger.info(f'Returning directory to {cwd}')
    os.chdir(cwd)

    return

def update_calibration_files(repo='NASA'):
    """
    Function to download/update XMM calibration files.

    Parameters
    ----------
    repo : str, optional
        Download repository. Allowed options are 'NASA' and 'ESA'. Not case 
        sensitive. By default 'NASA'.

    Returns
    -------
    result
        Subprocess return.

    Raises
    ------
    Exception
        SAS_CCFPATH not set.
    """

    sas_ccfpath = os.environ.get('SAS_CCFPATH')
    if not sas_ccfpath:
        raise Exception('SAS_CCFPATH not set. Please define it.')

    esa_or_nasa = repo.lower()

    esa = ['esa','e','es','europe']
    nasa = ['nasa','n','na','nas','ns','nsa','us','usa','heasarc','hea']

    if esa_or_nasa in esa:
        cmd = f'rsync -v -a --delete --delete-after --force --include=\'*.CCF\' --exclude=\'*/\' sasdev-xmm.esac.esa.int::XMM_VALID_CCF {sas_ccfpath}'
    elif esa_or_nasa in nasa:
        cmd = f'wget -nH --no-remove-listing -N -np -r --cut-dirs=4 -e robots=off -l 1 -R "index.html*" https://heasarc.gsfc.nasa.gov/FTP/xmm/data/CCF/ -P {sas_ccfpath}'
    print(f'Downloading calibration data using the command:\n{cmd}')
    print('This may take a while...')
    time.sleep(1)
    result = subprocess.run(cmd, shell=True)

    return result

def install_sas(repo='NASA',sas_version='21.0.0'):
    """
    !!WARNING!! EXPERIMENTAL!
    No guarentees this will work.
    Only tested with Ubuntu v. 20 and 22

    Parameters
    ----------
    repo : str, optional
        Download repository. Allowed options are 'NASA' and 'ESA'. Case 
        sensitive. By default 'NASA'.
    sas_version : str, optional
        SAS version to download. By default '21.0.0'.

    Raises
    ------
    Exception
        Repository '{repo}' not recognized.
    Exception
        Ubuntu version {version} not recognized.
    Exception
        Linux distribution {distribution} not supported.
    """

    tar_file = f'sas_{sas_version}-'

    if repo == 'NASA':
        base_path = f'https://heasarc.gsfc.nasa.gov/FTP/xmm/software/sas/{sas_version}/'
    elif repo == 'ESA':
        base_path = f'https://sasdev-xmm.esac.esa.int/pub/sas/{sas_version}/'
    else:
        raise Exception(f"Repository '{repo}' not recognized. Use either 'NASA' or 'ESA'.")
        

    system = platform.system()
    
    if system == 'Linux':
        base_path = base_path+f'{system}/'
        output = subprocess.run(['lsb_release','-d'],capture_output=True,text=True)
        outlist = output.stdout.split()
        distribution = outlist[1]
        version = outlist[2]
        if distribution == 'Ubuntu':
            if '18.04' in version:
                version = '18.04'
            elif '20.04' in version:
                version = '20.04'
            elif '22.04' in version:
                version = '22.04'
            else:
                raise Exception(f"Ubuntu version {version} not recognized. Must be either '18.04', '20.04', or '22.04'.")
            dis_ver = f'{distribution}{version}'
            base_path = base_path+f'{dis_ver}/'
            tar_file = tar_file+f'{dis_ver}.tgz'
            download_link = base_path+tar_file
            print(base_path)
            print(tar_file)
            print(download_link)
            #test_link = 'https://heasarc.gsfc.nasa.gov/FTP/xmm/software/sparsebundle/components/DockerfileSAS'
            subprocess.run(['wget',download_link])
            subprocess.run(['tar','zxf',tar_file])
            subprocess.run(['./install.sh'],shell=True)
        else:
            raise Exception(f"Linux distribution {distribution} not supported.")

def generate_PPS_pattern(obsid: str = None,
                         instname: str = None, 
                         expflag: str = None,
                         expno: str = None,
                         product_type: str = None,
                         datasubsetno: str = None,
                         sourceno: str = None,
                         extension: str = None):
    """
    Function for generating a filename for downloading PPS files.

    PPS data product filenames take the 27.3 character form:

        POOOOOOOOOODDUEEETTTTTTSXXX.FFF

    P
        The character P, to identify the files as a PPS product file

    OOOOOOOOOO
        (obsid) Observation identifier 

    DD
        (instname) Data source identifier (instrument name)

    U
        (expflag) Exposure flag (1 character = S (sched), U (unsched), 
        X (not applicable))

    EEE
        (expno) Exposure number within the instrument observation (3 digits)

    TTTTTT
        (product_type) Product type (6 characters)

    S
        (datasubsetno) 0 or data subset number/character (1 character, 
        differentiates energy bands, OSWs, filters, orders etc.)

    XXX
        (sourceno) Source number or slew step number (3 characters, 
        hexadecimal). It is set to 000 in source products from EPIC-pn Timing 
        mode.

    FFF
        (extension) File format (3 characters)

    If inputs are not given then a wildcard "*" character will be inserted.

    Parameters
    ----------
    obsid : str, optional
        Obs ID, by default None.
    instname : str, optional
        Data source identifier (instrument name), by default None.
    expflag : str, optional
        Exposure flag, by default None.
    expno : str, optional
        Exposure number, by default None.
    product_type : str, optional
        Product type, by default None.
    datasubsetno : str, optional
        Data subset number/character, by default None.
    sourceno : str, optional
        Source number or slew step number, by default None.
    extension : str, optional
        File format, by default None.

    Returns
    -------
    str
        PPS filename pattern with wildcards.
    """

    if not obsid: obsid = '*'
    if not instname: instname = '*'
    if not expflag: expflag = '*'
    if not expno: expno = '*'
    if not product_type: product_type = '*'
    if not datasubsetno: datasubsetno = '*'
    if not sourceno: sourceno = '*'
    if not extension: extension = '*'

    filename = f'P{obsid}{instname}{expflag}{expno}{product_type}{datasubsetno}{sourceno}.{extension}'

    # Remove multiple "*"
    filename = re.sub(r'\*+', '*', filename)

    return filename

def load_json_from_package(filename: str):
    """
    Load a JSON file from a given package using importlib.resources.files().

    Parameters
    ----------
    filename : str
        The JSON file name inside the package.

    Returns
    -------
    dict
        Parsed JSON data.
    """
    
    try:
        # Locate the file inside the package
        file_path = resources.files("pysas") / filename
        
        # Open and read the JSON file
        with file_path.open('r', encoding='utf-8') as f:
            return json.load(f)
    
    except FileNotFoundError:
        print(f"Error: '{filename}' not found in package '{package}'.")
    except json.JSONDecodeError as e:
        print(f"Error decoding JSON: {e}")
    except ModuleNotFoundError:
        print(f"Error: Package '{package}' not found.")
    except Exception as e:
        print(f"Unexpected error: {e}")
    
_products = load_json_from_package(os.path.join('_data','PPS_product_names.json'))

PPS_Products = type('pps_products', (), {})()

PPS_Products.EPIC = _products['EPIC_products']
PPS_Products.RGS  = _products['RGS_products']
PPS_Products.OBS  = _products['Obs_products']
PPS_Products.OM   = _products['OM_products']

def parse_odf_filename(filepath):
    """
    Separates the filename from the path and parses the ODF/SDF filename
    according to the RRRR_obsidentif_IIUEEECCMMF.ZZZ convention.

    Parameters
    ----------
    filepath : str | Path
        ODF filename (+path, optional)

    Returns
    -------
    parsed_info : dict
        Dictionary with information parsed from the filename.
    """
    # 1. Separate filename from the path
    filename = os.path.basename(filepath)
    
    # 2. Define the regex pattern for RRRR_obsidentif_IIUEEECCMMF.ZZZ
    # Breaking down the pattern:
    # RRRR (4) _ PPPPPPOOLL (10) _ II (2) U (1) EEE (3) CC (2) MM (2) F (1) \. ZZZ (3)
    pattern = r'^([A-Z0-9]{4})_([A-Z0-9]{10})_([A-Z0-9]{2})([A-Z0-9])([A-Z0-9]{3})([A-Z0-9]{2})([A-Z0-9]{2})([A-Z0-9])\.([A-Z0-9]{3})$'
    
    # Use re.IGNORECASE to ensure it handles lower case gracefully, though spec says all upper
    match = re.match(pattern, filename.upper())
    
    if not match:
        raise ValueError(f"Filename '{filename}' does not match the expected ODF/SDF format (RRRR_obsidentif_IIUEEECCMMF.ZZZ).")
        
    # Extract the matched groups
    rrrr, obsidentif, ii, u, eee, cc, mm, f, zzz = match.groups()
    
    # --- Look-up Dictionaries for descriptive output ---
    
    instruments = {
        'OM': 'OM', 
        'R1': 'RGS1', 
        'R2': 'RGS2',
        'M1': 'EMOS1', 
        'M2': 'EMOS2', 
        'PN': 'EPN',
        'RM': 'ERM', 
        'SC': 'SC'
    }
    
    file_types = {
        'E': 'EventList', 'I': 'Image', 'X': 'Auxiliary',
        'H': 'Housekeeping', 'S': 'Spacecraft', 'M': 'Summary'
    }
    
    # Default data content (MM) map. Overlaps/Exceptions handled below.
    data_content = {
        'AT': 'Spacecraft attitude', 'AU': 'EPIC or RGS auxiliary', 'BU': 'EPIC PN burst',
        'CC': 'EPIC counting cycle report', 'CI': 'EPIC MOS compressed timing',
        'D1': 'DPP non-periodic Housekeeping', 'D2': 'DPP non-periodic Housekeeping',
        'DI': 'EPIC MOS or RGS diagnostic', 'DL': 'EPIC PN discarded lines data',
        'DP': 'RGS Digital Pre-Processor non periodic housekeeping',
        'ES': 'EPIC Radiation Monitor (ERC) spectra', 'FA': 'OM fast',
        'HB': 'EPIC high bit rate interface buffer size non-periodic housekeeping',
        'HC': 'EPIC high bit rate interface configuration non-periodic housekeeping',
        'IM': 'EPIC or OM imaging', 'NO': 'EPIC PN noise data',
        'NP': 'OM non-periodic housekeeping', 'OF': 'RGS offset file',
        'OD': 'EPIC PN offset data', 'OV': 'EPIC MOS offset / variance',
        'P1': 'Spacecraft housekeeping 1 periodic housekeeping',
        'P2': 'Spacecraft housekeeping 2 periodic housekeeping',
        'P3': 'Spacecraft Attitude 1 periodic housekeeping',
        'P4': 'Spacecraft Attitude 2 periodic housekeeping',
        'P5': 'Spacecraft SYS_HK_SID0 periodic housekeeping',
        'P6': 'Spacecraft SYS_HK_SID1 periodic housekeeping',
        'P7': 'Spacecraft SYS_HK_SID4 periodic housekeeping',
        'P8': 'Spacecraft SYS_HK_SID5 periodic housekeeping',
        'P9': 'Spacecraft SYS_HK_SID6 periodic housekeeping',
        'PC': 'RGS CCD temperature periodic housekeeping',
        'PM': 'EPIC PN main periodic housekeeping',
        'PT': 'EPIC MOS bright pixel table non-periodic housekeeping',
        'PE': 'EPIC MOS or OM periodic housekeeping', 'RA': 'Raw Attitude file',
        'RF': 'OM reference frame (auxiliary file)', 'RI': 'EPIC MOS reduced imaging',
        'RO': 'Spacecraft reconstructed orbit', 'SP': 'RGS spectroscopy',
        'SU': 'Summary information', 'TC': 'Spacecraft time correlation',
        'TH': 'OM tracking history (auxiliary file)', 'TI': 'EPIC timing',
        'TM': 'EPIC thermal monitoring limits non-periodic housekeeping',
        'WD': 'OM priority window data (auxiliary file)'
    }
    
    # Handle Data Content (MM) Context/Overlaps
    mm_desc = data_content.get(mm)
    
    if mm == 'EC':
        mm_desc = "EPIC MOS extra heating config non-periodic housekeeping" if ii in ['M1', 'M2'] else "EPIC Radiation Monitor (ERC) count rate" if ii == 'RM' else "Unknown 'EC'"
    elif mm == 'HT':
        mm_desc = "EPIC MOS high bit rate interface threshold values" if ii in ['M1', 'M2'] else "RGS high time resolution" if ii in ['R1', 'R2'] else "Unknown 'HT'"
    elif mm == 'PA':
        mm_desc = "EPIC PN additional periodic housekeeping" if ii == 'PN' else "OM priority field acquisition (auxiliary file)" if ii == 'OM' else "Unknown 'PA'"
    elif mm == 'PF':
        mm_desc = "RGS full periodic housekeeping" if ii in ['R1', 'R2'] else "OM priority fast (auxiliary file)" if ii == 'OM' else "Unknown 'PF'"
    elif mm.startswith('E') and mm[1].isdigit() and 1 <= int(mm[1]) <= 7:
        mm_desc = f"OM engineering (window {mm[1]})"

    # --- Construct Results Dictionary ---
    parsed_info = {
        'filename' : filename,
        'REVOLUT'  : rrrr,
        'OBS_ID'   : obsidentif,
        'INSTRUME' : instruments[ii],
        'EXP_ID'   : obsidentif+eee,
        'EXPIDSTR' : u+eee,
        'obs_type' : u,
        'exposure' : eee,
        'format'   : zzz,
        'file_type': f,
        'ftype_des': file_types[f],
        'content'  : mm, 
        'cont_des' : mm_desc,
    }

    if cc == '00':
        if parsed_info['INSTRUME'] == 'OM':
            parsed_info['SCIWIN'] = int(cc)
        else:
            parsed_info['CCDID'] = 0
    else:
        if 'EMOS' in parsed_info['INSTRUME']:
            parsed_info['CCDID']  = int(cc[0])
            parsed_info['mode']   = int(cc[1])
        elif parsed_info['INSTRUME'] == 'EPN':
            parsed_info['CCDID']  = int(cc)
        elif 'RGS' in parsed_info['INSTRUME']:
            parsed_info['CCDID']  = int(cc)
        elif parsed_info['INSTRUME'] == 'OM':
            parsed_info['SCIWIN'] = int(cc)

    return parsed_info

def parse_pps_filename(filepath):
    """
    Separates the filename from the path and parses the PPS filename
    according to the POOOOOOOOOODDZEEETTTTTTSXXX.FFF convention.

    Parameters
    ----------
    filepath : str | Path
        PPS filename (+path, optional)

    Returns
    -------
    file_info : dict
        Dictionary with information parsed from the filename.
    """

    # Separate filename from the path
    path, filename = path_and_filename(filepath)

    if len(filename) != 31:
        raise ValueError(f"Filename '{filename}' does not match the expected PPS format (POOOOOOOOOODDZEEETTTTTTSXXX.FFF).")

    file_info               = {}
    file_info['filename']   = filename
    file_info['path']       = path
    file_info['obsid']      = filename[1:11]   # OOOOOOOOOO
    file_info['inst_id']    = filename[11:13]  # DD
    file_info['exp_flag']   = filename[13:14]  # Z
    file_info['exp_num']    = filename[14:17]  # EEE
    file_info['prod_type']  = filename[17:23]  # TTTTTT
    file_info['subset_num'] = filename[23:24]  # S
    file_info['source_num'] = filename[24:27]  # XXX
    file_info['format']     = filename[28:]    # FFF

    if file_info['format'] == 'FTZ':
        prod_id = file_info['prod_type'] + '_FIT'
    else:
        prod_id = file_info['prod_type'] + file_info['format']

    file_info['prod_dict'] = {}

    if file_info['inst_id'] == 'M1' or \
       file_info['inst_id'] == 'M2' or \
       file_info['inst_id'] == 'PN' or \
       file_info['inst_id'] == 'EP':
        file_info['prod_dict'] = PPS_Products.EPIC[prod_id]
    elif file_info['inst_id'] == 'R1' or \
         file_info['inst_id'] == 'R2' or \
         file_info['inst_id'] == 'RG':
        file_info['prod_dict'] = PPS_Products.RGS[prod_id]
    elif file_info['inst_id'] == 'OM':
        file_info['prod_dict'] = PPS_Products.OM[prod_id]
    elif file_info['inst_id'] == 'OB':
        file_info['prod_dict'] = PPS_Products.OBS[prod_id]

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

    file_info['inst_desc'] = inst_dict[file_info['inst_id']]
    file_info['file_format_desc'] = file_dict[file_info['format']]

    return file_info

def parse_value(value, default_units, equivalence=None):
    if hasattr(value, "to_astropy"):
        value = value.to_astropy()
    if isinstance(value, Quantity):
        q = Quantity(value.value, value.unit)
    else:
        q = Quantity(value, default_units)
    return q.to(default_units, equivalencies=equivalence).value

def set_unit(value, default_units, equivalence=None):
    if hasattr(value, "to_astropy"):
        value = value.to_astropy()
    if isinstance(value, Quantity):
        q = Quantity(value.value, value.unit)
    else:
        q = Quantity(value, default_units)
    return q.to(default_units, equivalencies=equivalence)

def get_region(shape,values,is_pixels):
    """
    Retruns an astropy Region object. The values are a list of values that 
    define the region. They are as follows:

    - CIRCLE: [xCenter,yCenter,radius]
    - ANNULUS: [xCenter,yCenter,inner radius,outter radius]
    - ELLIPSE: [xCenter,yCenter,height,width,angle]
    - BOX: [xCenter,yCenter,height,width,angle]
    - POLYGON: [x1,y1,x2,y2,x3,y3,x4,y4,...]

    Parameters
    ----------
    shape : str
        Type of region. Allowed values are CIRCLE, ANNULUS, ELLIPSE, BOX, 
        POLYGON.
    values : list
        List of values to define the region.
    is_pixels : bool
        Whether or not the region is a sky region or a pixel region.

    Returns
    -------
    Region
        Sky or pixel region object.
    """

    shape = shape.upper()

    if not is_pixels:
        for i,val in enumerate(values):
            values[i] = parse_value(val,'deg')

    if shape == 'CIRCLE':
        # CIRCLE(xCenter,yCenter,radius)
        from regions import CircleSkyRegion, CirclePixelRegion
        if len(values) != 3:
            _logger.critical(f'A CIRCLE region should have exactly 3 values. Found {len(values)}.')
            return mask
        if is_pixels:
            center     = PixCoord(x=values[0], y=values[1])
            radius     = values[2]
            sky_region = CirclePixelRegion(center = center, 
                                           radius = radius)
        else:
            center     = SkyCoord(values[0], values[1], unit='deg', frame='fk5')
            radius     = values[2] * u.deg
            sky_region = CircleSkyRegion(center = center, 
                                         radius = radius)
    elif shape == 'ANNULUS':
        # ANNULUS(xCenter,yCenter,inner radius,outter radius)
        from regions import CircleAnnulusSkyRegion, CircleAnnulusPixelRegion
        if len(values) != 4:
            _logger.critical(f'An ANNULUS region should have exactly 4 values. Found {len(values)}.')
            return mask
        if is_pixels:
            center     = PixCoord(x=values[0], y=values[1])
            in_radius  = values[2]
            out_radius = values[3]
            sky_region = CircleAnnulusPixelRegion(center = center, 
                                                  inner_radius = in_radius,
                                                  outer_radius = out_radius)
        else:
            center     = SkyCoord(values[0], values[1], unit='deg', frame='fk5')
            in_radius  = values[2] * u.deg
            out_radius = values[3] * u.deg
            sky_region = CircleAnnulusSkyRegion(center = center, 
                                                inner_radius = in_radius,
                                                outer_radius = out_radius)
    elif shape == 'ELLIPSE':
        # ELLIPSE(xCenter,yCenter,height,width,angle)
        from regions import EllipseSkyRegion, EllipsePixelRegion
        if len(values) != 5:
            _logger.critical(f'An ELLIPSE region should have exactly 5 values. Found {len(values)}.')
            return mask
        if is_pixels:
            center     = PixCoord(x=values[0], y=values[1])
            height     = values[2]
            width      = values[3]
            angle      = values[4]
            sky_region = EllipsePixelRegion(center = center, 
                                            height = height,
                                            width  = width,
                                            angle  = angle)
        else:
            center     = SkyCoord(values[0], values[1], unit='deg', frame='fk5')
            height     = values[2] * u.deg
            width      = values[3] * u.deg
            angle      = values[4] * u.deg
            sky_region = EllipseSkyRegion(center = center, 
                                          height = height,
                                          width  = width,
                                          angle  = angle)
    elif shape == 'BOX':
        # BOX(xCenter,yCenter,height,width,angle)
        from regions import RectangleSkyRegion, RectanglePixelRegion
        if len(values) != 5:
            _logger.critical(f'A BOX region should have exactly 5 values. Found {len(values)}.')
            return mask
        if is_pixels:
            center     = PixCoord(x=values[0], y=values[1])
            height     = values[2]
            width      = values[3]
            angle      = values[4]
            sky_region = RectanglePixelRegion(center = center, 
                                              height = height,
                                              width  = width,
                                              angle  = angle)
        else:
            center     = SkyCoord(values[0], values[1], unit='deg', frame='fk5')
            height     = values[2] * u.deg
            width      = values[3] * u.deg
            angle      = values[4] * u.deg
            sky_region = RectangleSkyRegion(center = center, 
                                            height = height,
                                            width  = width,
                                            angle  = angle)
    elif shape == 'POLYGON':
        # POLYGON(x1,y1,x2,y2,x3,y3,x4,y4,...)
        from regions import PolygonSkyRegion, PolygonPixelRegion
        if is_pixels:
            vertices   = PixCoord(x=values[::2], y=values[1::2])
            sky_region = PolygonPixelRegion(vertices = vertices)
        else:
            vertices   = SkyCoord(values[::2], values[1::2], unit='deg', frame='fk5')
            sky_region = PolygonSkyRegion(vertices = vertices)

    return sky_region

def path_and_filename(value):

    path_obj = Path(value)
    path     = str(path_obj.parent)
    filename = path_obj.name
    if '.' not in filename:
        filename = ''
        path     = str(path_obj)
    if path == '.':
        path = ''

    return path, filename

