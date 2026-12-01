import numpy as np
import time
import os
import lsst.meas.base
import lsst.pex.config
import lsst.afw.image
import lsst.afw.table
import lsst.meas.algorithms
import lsst.meas.deblender
import lsst.pex.exceptions
import lsst.meas.modelfit
import lsst.meas.extensions.gaap
import lsst.meas.extensions.convolved
import lsst.meas.extensions.shapeHSM
import lsst.meas.extensions.photometryKron
import lsst.ip.diffim
import lsst.pipe.base as pipeBase

from lsst.geom import Box2I, Extent2I, Point2I, Point2D
from lsst.drp.tasks.forcedPhotCoadd import ForcedPhotCoaddTask, ForcedPhotCoaddConfig
from lsst.pipe.base import InMemoryDatasetHandle

# Write catalog
from lsst.pipe.tasks.postprocess import (
    WriteObjectTableTask,
    TransformObjectCatalogTask,
    TransformObjectCatalogConfig,
)
from lsst.afw.table import SourceCatalog

import lsst.daf.butler as dafButler
import pandas as pd
import astropy.units as u
from astropy.table import QTable, Table, vstack
from multiprocessing import Process, Manager


class GaapTask(object):
    def __init__(self, tract, patch, bands, hsc_type='S20A',
                 repo='/projects/MERIAN/repo/', collections='S20A/deepCoadd_calexp',
                 is_merian=False, logger=None, log_level='INFO', merian_butler=None):
        """
        Run GAaP on one patch of one tract of HSC data.

        Parameters
        ----------
        tract : int.
            Tract number. E.g., 9813 (COSMOS field).
        patch : int.
            Patch number. E.g., 23. There are 81 patches in a tract.
        bands : list of str.
            List of bands to run GAaP on. E.g., ``['g', 'r', 'i', 'z', 'y']`` or ``'grizy'``.
        hsc_type : str, optional.
            The version of HSC data. E.g., 'S20A' or 'w_2022_40'. The default is 'S20A'.
        repo : str, optional.
            The path to the data repo. The default is '/projects/MERIAN/repo/'.
            If you use ``w_2022_40`` data, you need to specify the repo to be ``'/projects/HSC/repo/main'``.
        collections : str, optional.
            The collection of the data. The default is ``'S20A/deepCoadd_calexp'``.
            If you use ``w_2022_40`` data, you need to specify the collection to be ``'HSC/runs/RC2/w_2022_40/DM-36151'``.
        is_merian : bool, optional.
            Whether the data is from MERIAN. The default is False.
        logger : logging.Logger, optional.
            External logger other than the LSSTpipe logger. The default is None.
        log_level : str, optional.
            The log level. The default is ``'ERROR'``.
        """
        self.tract = tract
        self.patch = patch
        self.bands = bands
        self.repo = repo
        self.collections = collections
        self.log_level = log_level
        self.patch_old = f'{self.patch % 9},{self.patch // 9}'
        self.logger = logger
        self.merian_butler = merian_butler

        if self.logger is not None:
            logger.setLevel(self.log_level)

        if not is_merian:
            self.hsc_type = hsc_type
            self.exposures = {}
            self._get_exposure()
            manager = Manager()
            self.forcedSrcCats = manager.dict()

    def _get_exposure(self):
        """
        Load HSC exposures.
        """
        if self.hsc_type == 'S20A':
            self._checkHSCfile()
            for band in self.bands:
                self.exposures[band] = lsst.afw.image.ExposureF(
                    self.filenames[band])
        elif self.hsc_type == 'w_2022_04':
            assert self.hsc_type in self.collections, 'w04 data not in repo'
            butler = dafButler.Butler(self.repo)
            for band in self.bands:
                dataId = dict(tract=self.tract, patch=self.patch, band=band)
                self.exposures[band] = butler.get(
                    'deepCoadd_calexp',
                    collections=self.collections,
                    dataId=dataId,
                    instrument='HSC',
                    skymap='hsc_rings_v1',
                )
        elif self.hsc_type == 'w_2022_40':
            assert self.hsc_type in self.collections, 'w40 data not in repo'
            butler = dafButler.Butler(self.repo)
            for band in self.bands:
                dataId = dict(tract=self.tract, patch=self.patch, band=band)
                self.exposures[band] = butler.get(
                    'deepCoadd_calexp',
                    collections=self.collections,
                    dataId=dataId,
                    instrument='HSC',
                    skymap='hsc_rings_v1',
                )
        if self.logger is not None:
            self.logger.debug(
                'Loaded HSC {} deepCoadd_calexp images in {} bands'.format(self.hsc_type, self.bands))

    def _checkHSCfile(self):
        """
        Check if HSC S20A data for the given tract and patch exist.
        """
        self.filenames = {}
        foundbands = ""
        for band in self.bands:
            self.filenames[band] = os.path.join(self.repo, self.collections, str(self.tract), str(self.patch_old),
                                                f'calexp-HSC-{band.upper()}-{self.tract}-{self.patch_old}.fits')
            if os.path.isfile(self.filenames[band]):
                foundbands += band
        notfoundbands = self.bands.replace(foundbands, "")

        if foundbands == "":
            raise FileNotFoundError(
                f'File {self.filenames[notfoundbands[0]]} not found for all filters')
        elif foundbands != self.bands:
            print(f'File {self.filenames[notfoundbands[0]]} not found for filters {notfoundbands}')
            print(f'Running GAaP only on filters {foundbands}')
            self.bands = foundbands

    def load_merian_reference(self, band='N708', repo='/projects/MERIAN/repo/',
                              collections='DECam/runs/merian_dr2/cosmos_test_step3_retry_makeup_4', range=None,
                              scarlet_dataset='deepCoadd_scarletModelData'):
        """
        Load Merian data as reference for forced photometry.
        We use the scarlet footprint from Merian.

        Parameters
        ----------
        band: str, optional.
            The band of the reference catalog. The default is 'N708'.
        repo: str, optional.
            The path to the Merian repo. The default is '/projects/MERIAN/repo/'.
        collections: str, optional.
            The collection of the Merian data. The default is 'DECam/runs/merian/dr1_wide'.
            You may change it if you want to use other Merian data release.
        range: list of int, optional.
            This is used to specify the range of PARENTS in the reference catalog.
            In the debug mode, we only use a small range of PARENTS to save time.
            The children of these parents will be included automatically.
            In production mode, please set ``range=None``.
        """
        self.merian_refBand = band
        self.merian = GaapTask(self.tract, self.patch, None,
                               [band], repo, collections,
                               is_merian=True)

        if self.merian_butler is None:
            print("New butler")
            self.merian_butler = dafButler.Butler(repo)

        self.merian.dataId = dict(tract=self.tract, patch=self.patch,
                                  band=band, skymap='hsc_rings_v1')
        self.refCat = self.merian_butler.get(
            'deepCoadd_ref',
            collections=self.merian.collections,
            dataId=self.merian.dataId,
            instrument='DECam',
        )
        self.refCatInBand = self.merian_butler.get(
            'deepCoadd_meas',
            collections=self.merian.collections,
            dataId=self.merian.dataId,
            instrument='DECam',
        )
        if range is not None:
            parents = np.arange(range[0], range[1], 1)
            temp = self.refCat[parents[0]:parents[-1] + 1]
            for parent in parents:
                childrens = np.where(
                    self.refCat['parent'] == self.refCat['id'][parent])[0]
                if len(childrens) > 0:   # isolated sources have no children
                    temp.extend(self.refCat[childrens[0]:childrens[-1] + 1])
            self.refCat = temp.copy()

            temp = self.refCatInBand[parents[0]:parents[-1] + 1]
            for parent in parents:
                childrens = np.where(
                    self.refCatInBand['parent'] == self.refCatInBand['id'][parent])[0]
                if len(childrens) > 0:
                    temp.extend(self.refCatInBand[childrens[0]:childrens[-1] + 1])
            self.refCatInBand = temp.copy()

        # We use the scarlet model data to get the footprint.
        # NOTE: dataset name is configurable because the merian_dr2_v2 runs write it as
        # 'deepCoadd_scarletModelData_lsst' (storage-class rename vs the old repo type),
        # and the collection now follows self.merian.collections instead of a hardcoded
        # run1 collection (which silently read the WRONG models for any other run).
        self.footprintCatInBand = self.merian_butler.get(
            scarlet_dataset,
            collections=self.merian.collections,
            dataId=self.merian.dataId,
            instrument='DECam',
        )

        self.refExposure = self.merian_butler.get(
            'deepCoadd_calexp',
            collections=self.merian.collections,
            dataId=self.merian.dataId,
            instrument='DECam',
        )

        self.exposureDataId = self.merian_butler.registry.expandDataId(
            self.merian.dataId)

        print("Deleting merian_butler")
        del self.merian_butler

        # There can be very small differences in the WCS, so we need to make sure they are the same
        # If they are the same, then we overwrite the WCS in the exposure with the reference WCS
        for band in self.bands:
            if checkWcsEqual(self.exposures[band].getWcs(), self.refExposure.getWcs()) and self.hsc_type == 'S20A':
                self.exposures[band].setWcs(self.refExposure.getWcs())

        if self.logger is not None:
            self.logger.debug(
                f'Loaded Merian reference catalog and image in {self.merian_refBand} band')

    def setDefaultMeasureConfig(self):
        """
        Set default measurement config for ``ForcedPhotCoaddTask``.
        """
        measureConfig = ForcedPhotCoaddConfig()
        measureConfig.footprintDatasetName = 'LsstScarletModelData'

        # Add plugins
        measureConfig.measurement.plugins.names.add("base_PsfFlux")
        measureConfig.measurement.plugins.names.add(
            "base_CircularApertureFlux")
        measureConfig.measurement.plugins.names.add("base_SdssShape")
        measureConfig.measurement.plugins.names.add("base_SdssCentroid")
        measureConfig.measurement.plugins.names.add("base_Blendedness")
        measureConfig.measurement.plugins.names.add(
            'modelfit_DoubleShapeletPsfApprox')
        measureConfig.measurement.plugins.names.add('modelfit_CModel')

        measureConfig.measurement.plugins.names.add("ext_photometryKron_KronFlux")
        # NOTE (w_2026_29): classification + shapeHSM plugins are single-frame only in
        # the current stack (absent from the FORCED registry) -- extendedness and HSM
        # shape columns cannot be produced here and are pruned from Object_w2026.yaml.

        measureConfig.measurement.plugins.names.add("ext_gaap_GaapFlux")
        measureConfig.measurement.plugins["ext_gaap_GaapFlux"].doMeasure = True
        measureConfig.measurement.plugins["ext_gaap_GaapFlux"].doPsfPhotometry = True
        measureConfig.measurement.plugins["ext_gaap_GaapFlux"].doOptimalPhotometry = True
        measureConfig.measurement.plugins["ext_gaap_GaapFlux"].sigmas = [
            0.5, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.5, 2.0, 2.5, 3.0, 3.5]

        measureConfig.measurement.slots.apFlux = 'base_CircularApertureFlux_12_0'
        measureConfig.measurement.slots.modelFlux = 'modelfit_CModel'
        measureConfig.measurement.slots.psfFlux = 'base_PsfFlux'

        self.measureConfig = measureConfig

    def setLogger(self, task):
        """
        Set logger for the measurement task.
        """
        import logging
        task.log.setLevel(self.log_level)
        if not task.log.hasHandlers():
            logger = logging.getLogger('simple_example')
            logger.setLevel(logging.DEBUG)
            ch = logging.StreamHandler()
            ch.setLevel(logging.DEBUG)
            task.log.addHandler(ch)

    def runAll(self, pool=None):
        """
        Run ``gaap`` photometry on all bands.

        Parameters
        ----------
        pool : multiprocessing.Pool, optional.
            The multiprocessing pool to parallelize the measurements on different bands.
        """
        if pool is not None:
            if self.logger is not None:
                self.logger.debug(
                    'Running ForcedPhotCoaddTask on all bands using multiprocessing')
            successbands = pool.map(self.run, self.bands)
            pool.close()
            pool.join()
            self.bands = "".join(successbands)

        else:
            for band in self.bands:
                self.run(band)

    def run(self, band):
        """
        Run ``gaap`` photometry on a single band.
        """
        # w_2026_29's ForcedPhotCoaddTask destroys the scarlet model data as it attaches
        # footprints (removeScarletData=True hardcoded) -- fine in the pipeline where
        # every band butler.gets its own copy, fatal here where ONE in-memory model is
        # shared across bands: the first band consumed it and later bands got footprints
        # only for isolated sources (~16%). Keep the models intact between bands.
        class _KeepScarlet(ForcedPhotCoaddTask):
            def _attachScarletFootprints(self, catalog, modelData, exposure, band):
                from lsst.meas.extensions.scarlet.io import updateCatalogFootprints
                redistributeImage = exposure if self.config.doConserveFlux else None
                updateCatalogFootprints(
                    modelData=modelData, catalog=catalog, band=band,
                    imageForRedistribution=redistributeImage,
                    removeScarletData=False, updateFluxColumns=False)

        measureTask = _KeepScarlet(
            refSchema=self.refCat.schema, config=self.measureConfig)
        self.setLogger(measureTask)
        if self.logger is not None:
            logger = self.logger
        else:
            logger = measureTask.log

        logger.info(
            f'    - Patch {self.patch}: Generating ForcedPhotCoadd catalog for {band} band')

        # Pre-filter parents that will crash because scarlet can't compute the PSF
        catalog = measureTask.measurement.generateMeasCat(
            self.exposures[band], self.refCat, self.refExposure.wcs)
        parents = catalog[catalog["parent"] == 0]
        for parent in parents:
            parentId = parent.getId()
            try:
                self.footprintCatInBand.blends[parentId]
                try:
                    position = Point2D(self.footprintCatInBand.blends[parentId].psfCenter)
                    self.exposures[band].getPsf().computeKernelImage(position).array[None, :, :]
                except:
                    del self.footprintCatInBand.blends[parentId]
            except:
                continue

        measCat, exposureID = measureTask.generateMeasCat(
            dataId=self.exposureDataId,
            exposure=self.exposures[band],
            refCat=self.refCat,
            refCatInBand=self.refCatInBand,
            refWcs=self.refExposure.wcs,
            footprintData=self.footprintCatInBand,
        )
        # Sources whose blends were pre-filtered above (PSF not computable in this
        # band) come out of generateMeasCat with footprint=None. w_2026_29's
        # NoiseReplacer can neither take None (AttributeError) nor empty footprints
        # (it drops them from its id map and a child's parent-chain walk then
        # KeyErrors). Deletions are whole-blend, so drop those FAMILIES entirely --
        # from measCat AND the band's refCat view, keeping the two 1:1 as
        # ForcedMeasurementTask requires. Other bands are unaffected (self.refCat
        # itself is never modified).
        import numpy as _np
        _good = _np.array([_s.getFootprint() is not None for _s in measCat], dtype=bool)
        refCatBand = self.refCat
        if not _good.all():
            logger.info(f'    - Patch {self.patch}: {band} band: dropping '
                        f'{int((~_good).sum())} sources from PSF-filtered blends')
            measCat = measCat.subset(_good).copy(deep=True)
            refCatBand = self.refCat.subset(_good).copy(deep=True)

        logger.info(
            f'    - Patch {self.patch}: Running ForcedPhotCoaddTask on {band} band')
        print(
            f"# Starting the GAaP measureTask for patch={self.patch}, band={band} at", time.ctime())
        t1 = time.time()
        measureTask.run(measCat,
                        self.exposures[band],
                        refCat=refCatBand,
                        refWcs=self.refExposure.wcs,
                        exposureId=exposureID)
        t2 = time.time()
        logger.info(
        f'    - Patch {self.patch}: band {band}, Finished ForcedPhotCoaddTask in {(t2 - t1):.2f} seconds')
        print(
            f"# Finished the GAaP measureTask for band {band} in %.2f seconds." % (t2 - t1))
        self.forcedSrcCats[band] = measCat
        return(band)

    def writeObjectTable(self):
        """
        Merge per-band forced photometry catalogs into a multi-band object table.
        Returns a pandas DataFrame with a 3-level MultiIndex (dataset, band, column).
        """
        writeTask = WriteObjectTableTask()
        catalogs = {}
        for band in self.bands:
            catalogs[band] = {
                'forced_src': self.forcedSrcCats[band],
                # Serve forced_src data for meas-based functors since we have no separate meas catalog
                'meas': self.forcedSrcCats[band],
            }
        self.deepCoadd_obj = writeTask.run(catalogs, self.tract, self.patch)
        if self.logger is not None:
            self.logger.info(
                f'    - Patch {self.patch}: Finished WriteObjectTableTask')

    def transformObjectCatalog(self, functorFile=None):
        """
        Produce a flattened Object Table using functor transformations.

        Parameters
        ----------
        functorFile : str.
            Path to a YAML functor file. If not specified, use the LSST default.
        """
        import warnings
        warnings.filterwarnings("ignore")

        # Checkpoint for offline transform debugging (cheap vs re-measuring): the
        # GAAP_DEBUG_DUMP env var names a pickle to dump (deepCoadd_obj, refCat) into.
        import os as _os, pickle as _pickle
        if _os.environ.get("GAAP_DEBUG_DUMP"):
            with open(_os.environ["GAAP_DEBUG_DUMP"], "wb") as _fh:
                _pickle.dump({"deepCoadd_obj": self.deepCoadd_obj,
                              "refCat": self.refCat.asAstropy().to_pandas()}, _fh)

        handle = InMemoryDatasetHandle(self.deepCoadd_obj, storageClass="DataFrame")
        # Pass the reference catalog for ref-based columns (detect_isPrimary, etc.)
        ref_handle = InMemoryDatasetHandle(self.refCat)
        # Provide empty handles for multiband datasets not available in standalone mode
        empty_handle = InMemoryDatasetHandle(pd.DataFrame())

        transConfig = TransformObjectCatalogConfig()
        if functorFile is not None:
            transConfig.functorFile = functorFile

        # w_2026_29's task transforms EVERY dataset in datasets_multiband and crashes on
        # ones with no functors (CompositeFunctor({}) -> 'No objects to concatenate').
        # We produce no epoch/multiprofit tables, so restrict to the ref dataset only.
        class _TransformRefOnly(TransformObjectCatalogTask):
            datasets_multiband = ("ref",)

        transTask = _TransformRefOnly(config=transConfig)
        transTask.log.setLevel('FATAL')

        result = transTask.run(
            handle=handle,
            funcs=transTask.funcs,
            dataId={'tract': self.tract, 'patch': self.patch},
            handle_ref=ref_handle,
        )
        self.objectTable = result.outputCatalog

        if self.logger is not None:
            self.logger.info(
                f'    - Patch {self.patch}: Finished TransformObjectCatalogTask')

    def saveObjectTable(self):
        """
        Save the ``objectTable`` to a FITS file.
        """
        self.outCat = QTable(self.objectTable)
        self.outCatDir = os.path.join(self.repo, 'S20A', 'gaapTable',
                                      str(self.tract), str(
                                          self.patch_old))
        self.outCatFileName = os.path.join(self.outCatDir,
                                           f'objectTable_{self.tract}_{self.patch_old}_{self.hsc_type}.fits')
        if not os.path.isdir(self.outCatDir):
            os.makedirs(self.outCatDir)
        self.outCat.write(self.outCatFileName, overwrite=True)
        if self.logger is not None:
            self.logger.info(
                f'    - Patch {self.patch}: Wrote GAaP table to {self.outCatFileName}')
        print('Wrote GAaP table to', self.outCatFileName)


def consolidateObjectTables(patches, tract=9813, hsc_type='S20A', repo='/projects/MERIAN/repo/'):
    """
    Concatenate catalogs in multiple patches.

    Parameters
    ----------
    patches : list of int.
        List of patches, in modern format. If given an empty list, all Merian-reduced patches
        in the tract are used.
    tract : int.
        Tract number.
    hsc_type : str.
        The version of HSC data. E.g., ``S20A`` or ``w_2020_40``.
    repo : str, optional.
        The path to the data repo. The default is '/projects/MERIAN/repo/'.    """

    if len(patches) == 0:

        output_collection = "DECam/runs/merian_dr2/cosmos_test_step3_retry_makeup_4"
        skymap = "hsc_rings_v1"
        patches = findReducedPatches(tract, band="N708", output_collection=output_collection, skymap=skymap)

    cats = []
    for patch in patches:
        patch_old = f'{patch % 9},{patch // 9}'
        inCatDir = os.path.join(repo, 'S20A', 'gaapTable',
                                str(tract), str(patch_old))
        inCatFileName = os.path.join(inCatDir,
                                     f'objectTable_{tract}_{patch_old}_{hsc_type}.fits')
        cats.append(Table.read(inCatFileName))
    return vstack(cats)


def consolidateMerianCats(patches, tract=9813, collections='DECam/runs/merian_dr2/cosmos_test_step3_retry_makeup_4',
                          repo='/scratch/gpfs/MERIAN/repo/main/'):
    """
    Concatenate Merian catalogs in multiple patches.

    Parameters
    ----------
    patches : list of int.
        List of patches, in modern format.
    tract : int.
        Tract number.
    """
    import lsst.daf.butler as dafButler
    # DR2 port fix: the butler repo is a parameter (/projects is not mounted on compute
    # nodes; the DR2 run lives in /scratch). Callers must pass `collections` -- the
    # default above is the DR1-era run1 TEST collection kept only for old callers.
    butler = dafButler.Butler(repo)

    cats = []
    for patch in patches:
        patch_old = f'{patch % 9},{patch // 9}'
        dataId = dict(tract=tract, patch=patch)
        refCat = butler.get(
            'objectTable',
            collections=collections,
            dataId=dataId,
            instrument='DECam',
            skymap='hsc_rings_v1',
        )
        # DR2 port fix: the current stack serves objectTable as an astropy Table
        # (ArrowAstropy); the DR1-era repo served a pandas DataFrame indexed by objectId.
        if not isinstance(refCat, Table):
            refCat = Table.from_pandas(refCat, index=True)
        cats.append(refCat)
    return vstack(cats)


def checkWcsEqual(wcs1, wcs2):
    """
    Check whether two WCS are equal (within some tolerance).

    Parameters
    ----------
    wcs1, wcs2 : `lsst.afw.geom.SkyWcs`.
    """
    # Check origin pixel
    d = wcs1.getPixelOrigin() - wcs2.getPixelOrigin()
    flag = (np.abs(d.x) < 1e-6) & (np.abs(d.y) < 1e-6)
    # Check transfom matrix
    flag &= np.all(np.abs(wcs1.getCdMatrix() - wcs2.getCdMatrix()) < 1e-8)
    return flag


def NaiveLogger(filename):
    import logging
    logging.basicConfig(filename=filename,
                        filemode='a',
                        format='%(asctime)s, %(name)s: %(levelname)s %(message)s',
                        datefmt='%H:%M:%S',
                        level=logging.INFO)
    logger = logging.getLogger('GaapMaster')

    return logger
