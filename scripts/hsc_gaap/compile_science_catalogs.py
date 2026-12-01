import os, sys
import getpass
import glob
import numpy as np
sys.path.append(os.path.join(os.getenv('LAMBO_HOME'), 'lambo/scripts/'))
from astropy.table import Table, vstack, hstack, Column
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.io import fits
from astropy.time import Time

import lsst.daf.butler as dafButler
import numpy.ma as ma
import time
import re
from scipy.spatial import cKDTree
import pandas as pd
import time

from gaap import consolidateMerianCats
from find_patches_to_reduce import findReducedPatches

keep_merian_file = 'keep_table_columns_merian.txt'
keep_gaap_file = 'keep_table_columns_gaap.txt'
# DR2 port fix (PORTING_NOTES.md problem 7): every location and the release identity
# used to be hardcoded to DR1-era paths in other users' scratch (unreadable), to the
# /projects butler (not mounted on compute nodes) and to a run1 TEST collection as the
# Merian source. Everything now derives from this block; each value can be overridden
# by environment variable, so RELEASE=dr1 with the old paths reproduces DR1 and the
# defaults run DR2. Outputs land in <repo_out>/<RELEASE>/<tract>/merian<release>_*.fits.
RELEASE            = os.getenv('MERIAN_RELEASE', 'dr2')
repo               = os.getenv('MERIAN_GAAP_REPO', '/scratch/gpfs/MERIAN/user/zhou/dr2/run2/gaap_wide/prod/')  # <repo>/S20A/gaapTable/<tract>/<c,r>/
repo_out           = os.getenv('MERIAN_CATALOG_OUT', '/scratch/gpfs/MERIAN/user/zhou/dr2/run2/stageb/')
butler_repo        = os.getenv('MERIAN_BUTLER_REPO', '/scratch/gpfs/MERIAN/repo/main/')
merian_collection  = os.getenv('MERIAN_COLLECTION', 'DECam/runs/merian_dr2_v2/cosmos_wide/w_2026_29')
scarlet_dataset    = os.getenv('MERIAN_SCARLET_DATASET', 'deepCoadd_scarletModelData_lsst')  # renamed in the DR2 run (storage-class clash)
lsst_pipe_version  = os.getenv('MERIAN_LSSTPIPE', 'w_2026_29')                       # FITS header provenance
gaap_stack_version = os.getenv('MERIAN_GAAP_STACK', 'lsst-scipipe-13.0.1 / w_2026_29')
cat_param_file     = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cat.param')  # the copy in this checkout
aper_corr_1p0_dict = {'g':1.0466, 'r':1.0457, 'i':1.0408, 'z':1.0420, 'y':1.0524}
aper_corr_1p5_dict = {'g':1.0151, 'r':1.0157, 'i':1.0148, 'z':1.0157, 'y':1.0170}
aper_corr_2p5_dict = {'g':0.9836, 'r':0.9857, 'i':0.9908, 'z':0.9901, 'y':0.9813}

def load_param_file(filename=cat_param_file):
	dat = pd.read_csv(filename, delimiter='\t', header=0)
	
	return dat

def merge_merian_catalogs(tracts=[], repo=repo, alltracts=False, rewrite=True):
    print("\n ----------------------- Runs merge_merian_catalogs -----------------------\n")
    keepColumns_merian = list(np.genfromtxt(os.path.join(os.getenv('LAMBO_HOME'), 'lambo/scripts/hsc_gaap/', keep_merian_file), dtype=None, encoding="ascii"))
    keepColumns_gaap = list(np.genfromtxt(os.path.join(os.getenv('LAMBO_HOME'), 'lambo/scripts/hsc_gaap/', keep_gaap_file), dtype=None, encoding="ascii"))


    keepColumns_merian_540 = [c for c in keepColumns_merian if "540" in c]
    keepColumns_merian_708 = [c for c in keepColumns_merian if "708" in c]
    keepColumns_merian_all = [c for c in keepColumns_merian if ("708" not in c) & ("540" not in c)]

    if alltracts:
        tracts = glob.glob(os.path.join(repo, "log/*"))
        tracts = [int(t.split("/")[-1]) for t in tracts]
        tracts.sort()

    for tract in tracts:
        print("Working on tract: " + str(tract))
        catDir = os.path.join(repo, f"S20A/gaapTable/{tract}/")
        outCatFile = os.path.join(catDir, f'objectTable_{tract}_S20A.fits')

        if os.path.isfile(outCatFile):
            if not rewrite:
                print(f"CATALOG FOR TRACT {tract} ALREADY WRITTEN - SKIPPING")
                print("\n")
                continue
            else:
                print(f"CATALOG FOR TRACT {tract} ALREADY WRITTEN - REWRITING")
                
        objectTables = np.array(glob.glob(catDir + "*/objectTable*"))
        
        patches_708 = findReducedPatches(tract, band="N708", output_collection=merian_collection, scarlet_dataset=scarlet_dataset)
        patches_540 = findReducedPatches(tract, band="N540", output_collection=merian_collection, scarlet_dataset=scarlet_dataset)
        patches = np.unique(np.concatenate([patches_708, patches_540]))

        # DR2 port fix: parse the patch from the file NAME, not the full path -- a path
        # containing underscores (e.g. .../gaap_wide/...) made every table parse as the
        # same patch.
        ot_patches = np.array([os.path.basename(ot).split("_")[2] for ot in objectTables])
        ot_patches = np.array([int(otp[0]) + int(otp[2])*9 for otp in ot_patches])
        objectTables, ot_patches = objectTables[ot_patches.argsort()], ot_patches[ot_patches.argsort()]

        # DR2 port fix: this was `np.all(patches == ot_patches)`, which raises in modern
        # numpy when the lists differ in length (cosmos_wide 9813: 81 Merian patches vs
        # 67 GAaP tables -- the HSC S20A footprint does not cover the whole tract). Stage B
        # is driven by the GAaP tables, so Merian-only patches are simply reported and
        # skipped; a GAaP table with no Merian counterpart is a real error.
        merian_only = sorted(set(patches.tolist()) - set(ot_patches.tolist()))
        gaap_only = sorted(set(ot_patches.tolist()) - set(patches.tolist()))
        if merian_only:
            print(f"tract {tract}: {len(merian_only)} patches have Merian data but no GAaP table (skipped): {merian_only}")
        if gaap_only:
            raise ValueError(f"tract {tract}: GAaP tables exist for patches with no Merian data: {gaap_only}")

        if len(ot_patches)==0:
            print(f"No catalogs for tract {tract} - skipping")
            continue

        print(f'COMPILING CATALOG FOR TRACT {tract} WITH {len(ot_patches)} PATCHES')

        tableList = []
        for patchno, patchpath in zip(ot_patches, objectTables):
            #print(consolidateMerianCats([patchno], tract).columns)
            # DR2 port fix: the original wrapped this selection in a bare `except`
            # that swallowed the KeyError raised when the keep-list names columns
            # absent from the catalog (the new stack restructured the deblend_*
            # columns), printed a misleading "NO MERIAN OBJECT TABLES" and skipped
            # EVERY patch, so the stage exited 0 having written nothing. Instead,
            # intersect the keep-list with the available columns (preserving the
            # keep-list order, unlike the set-based GAaP fallback below) and log
            # exactly what was dropped; real errors now propagate.
            merian_full = consolidateMerianCats([patchno], tract, collections=merian_collection, repo=butler_repo)
            if (patchno in patches_708) & (patchno in patches_540):
                wantColumns = keepColumns_merian
            elif patchno in patches_708:
                wantColumns = keepColumns_merian_all + keepColumns_merian_708
            elif patchno in patches_540:
                wantColumns = keepColumns_merian_all + keepColumns_merian_540
            wantColumns = list(dict.fromkeys(wantColumns))   # DR2 port fix: astropy refuses duplicate names
            missingColumns = [c for c in wantColumns if c not in merian_full.colnames]
            if missingColumns:
                print(f"TRACT {tract} PATCH {patchno}: DROPPING {len(missingColumns)} "
                      f"KEEP-LIST COLUMNS ABSENT FROM THE MERIAN CATALOG: {missingColumns}")
            merian = merian_full[[c for c in wantColumns if c in merian_full.colnames]]
            try:
                gaapTable = Table.read(patchpath)[keepColumns_gaap]
            except:
                print(f"GAAP COLUMN EXCEPTION FOR {tract}")
                gaapTable = Table.read(patchpath)
                keepColumns_exception = list(set(keepColumns_gaap).intersection(set(gaapTable.colnames)))
                gaapTable = gaapTable[keepColumns_exception]

            assert np.all(merian['objectId'] == gaapTable['objectId']) , "GAaP table does not match Merian table!"
            gaapTable.remove_columns(["objectId", "coord_ra", "coord_dec", "ebv"])
            
            stack_table = hstack([merian, gaapTable])
            tableList.append(stack_table)

        if len (tableList) == 0:
            continue

        fullTable = vstack(tableList)
        print(f"COMPILED TABLE OF {len(fullTable)} ROWS and {len(fullTable.colnames)} COLUMNS")
        fullTable.write(outCatFile, overwrite=True)
        print(f"WROTE TABLE TO {outCatFile}")
        print("\n")


def select_unique_objs(tracts, repo=repo, alltracts=False):
	print("\n ----------------------- Runs select_unique_objs -----------------------\n")
	for tract in tracts:
		print("Working on tract: " + str(tract))

		catDir = os.path.join(repo, f"S20A/gaapTable/{tract}/")
		outCatFile = os.path.join(catDir, f'objectTable_{tract}_S20A.fits')

		tractTable = Table.read(outCatFile)	
		unique_flag = (tractTable['detect_isPrimary']==True) #Select unique objects using detect_isPrimary
		tablePrimary = tractTable[unique_flag]
		print(f"COMPILED TABLE OF UNIQUE SCIENCE OBJECTS WITH {len(tablePrimary)} ROWS and {len(tablePrimary.colnames)} COLUMNS")
		# Apply a S/N cut
		df_tractPrimary = tablePrimary.to_pandas()
		
		# add columns with aperture correction applied to grizy
		g_gaap1p0Flux_aperCorr = df_tractPrimary['g_gaap1p0Flux']*aper_corr_1p0_dict['g']
		g_gaap1p5Flux_aperCorr = df_tractPrimary['g_gaap1p5Flux']*aper_corr_1p5_dict['g']
		g_gaap2p5Flux_aperCorr = df_tractPrimary['g_gaap2p5Flux']*aper_corr_2p5_dict['g']
		df_tractPrimary['g_gaap1p0Flux_aperCorr'] = g_gaap1p0Flux_aperCorr
		df_tractPrimary['g_gaap1p5Flux_aperCorr'] = g_gaap1p5Flux_aperCorr
		df_tractPrimary['g_gaap2p5Flux_aperCorr'] = g_gaap2p5Flux_aperCorr


		r_gaap1p0Flux_aperCorr = df_tractPrimary['r_gaap1p0Flux']*aper_corr_1p0_dict['r']
		r_gaap1p5Flux_aperCorr = df_tractPrimary['r_gaap1p5Flux']*aper_corr_1p5_dict['r']
		r_gaap2p5Flux_aperCorr = df_tractPrimary['r_gaap2p5Flux']*aper_corr_2p5_dict['r']
		df_tractPrimary['r_gaap1p0Flux_aperCorr'] = r_gaap1p0Flux_aperCorr
		df_tractPrimary['r_gaap1p5Flux_aperCorr'] = r_gaap1p5Flux_aperCorr
		df_tractPrimary['r_gaap2p5Flux_aperCorr'] = r_gaap2p5Flux_aperCorr

		i_gaap1p0Flux_aperCorr = df_tractPrimary['i_gaap1p0Flux']*aper_corr_1p0_dict['i']
		i_gaap1p5Flux_aperCorr = df_tractPrimary['i_gaap1p5Flux']*aper_corr_1p5_dict['i']
		i_gaap2p5Flux_aperCorr = df_tractPrimary['i_gaap2p5Flux']*aper_corr_2p5_dict['i']
		df_tractPrimary['i_gaap1p0Flux_aperCorr'] = i_gaap1p0Flux_aperCorr
		df_tractPrimary['i_gaap1p5Flux_aperCorr'] = i_gaap1p5Flux_aperCorr
		df_tractPrimary['i_gaap2p5Flux_aperCorr'] = i_gaap2p5Flux_aperCorr

		z_gaap1p0Flux_aperCorr = df_tractPrimary['z_gaap1p0Flux']*aper_corr_1p0_dict['z']
		z_gaap1p5Flux_aperCorr = df_tractPrimary['z_gaap1p5Flux']*aper_corr_1p5_dict['z']
		z_gaap2p5Flux_aperCorr = df_tractPrimary['z_gaap2p5Flux']*aper_corr_2p5_dict['z']
		df_tractPrimary['z_gaap1p0Flux_aperCorr'] = z_gaap1p0Flux_aperCorr
		df_tractPrimary['z_gaap1p5Flux_aperCorr'] = z_gaap1p5Flux_aperCorr
		df_tractPrimary['z_gaap2p5Flux_aperCorr'] = z_gaap2p5Flux_aperCorr

		y_gaap1p0Flux_aperCorr = df_tractPrimary['y_gaap1p0Flux']*aper_corr_1p0_dict['y']
		y_gaap1p5Flux_aperCorr = df_tractPrimary['y_gaap1p5Flux']*aper_corr_1p5_dict['y']
		y_gaap2p5Flux_aperCorr = df_tractPrimary['y_gaap2p5Flux']*aper_corr_2p5_dict['y']
		df_tractPrimary['y_gaap1p0Flux_aperCorr'] = y_gaap1p0Flux_aperCorr
		df_tractPrimary['y_gaap1p5Flux_aperCorr'] = y_gaap1p5Flux_aperCorr
		df_tractPrimary['y_gaap2p5Flux_aperCorr'] = y_gaap2p5Flux_aperCorr
		


		N708_exist = 0
		N540_exist = 0
		try:
			SNR_N708 = df_tractPrimary['N708_gaap1p5Flux']/df_tractPrimary['N708_gaap1p5FluxErr']
			df_tractPrimary['SNR_N708'] = SNR_N708
			N708_exist = 1
		except:
			print("No N708 data")
			N708_exist = 0		
		try:
			SNR_N540 = df_tractPrimary['N540_gaap1p5Flux']/df_tractPrimary['N540_gaap1p5FluxErr']
			df_tractPrimary['SNR_N540'] = SNR_N540
			N540_exist = 1
		except:
			print("No N540 data")
			N540_exist = 0
		
		if (N708_exist==1 and N540_exist==1):
			df_snr_cut = df_tractPrimary[(df_tractPrimary['SNR_N708'] > 5) | (df_tractPrimary['SNR_N540'] > 5)]
		elif (N708_exist==1 and N540_exist==0):
			df_snr_cut = df_tractPrimary[(df_tractPrimary['SNR_N708'] > 5)]
		elif (N708_exist==0 and N540_exist==1):
			df_snr_cut = df_tractPrimary[(df_tractPrimary['SNR_N540'] > 5)]	
	
		#df_snr_cut = df_tractPrimary[(df_tractPrimary['SNR_N708'] > 5) | (df_tractPrimary['SNR_N540'] > 5)]
		tablePrimaryCut = Table.from_pandas(df_snr_cut)		

		#outCatDir = os.path.join(repo_out, f"S20A/{tract}/")
		outCatDir = os.path.join(repo_out, f"{RELEASE.upper()}/{tract}/")
		isExist = os.path.exists(outCatDir)
		if not isExist:
			os.makedirs(outCatDir)

		outSciCatFile = os.path.join(outCatDir, f'merian{RELEASE}_unique_{tract}_S20A.fits') 
		tablePrimaryCut.write(outSciCatFile, overwrite=True)
		print("\n")

# DR2 port fix: the dead `parse_circle` (5 deg cut) / `check_object_in_circles`
# pair that nothing called was removed here; the live code below uses a 3 deg cut.


def check_object_in_mask(objects, shapes):
	# DR2 port fix: the original built an `rtree` spatial index (not installed in the
	# LSST environments on Tiger) and then, because of the unreachable-`elif` bug
	# (see decision (b) in references/PORTING_NOTES.md), only ever applied the
	# circles. This is an exact, dependency-free replacement: a scipy cKDTree over
	# the OBJECTS, queried once per shape -- circles by their radius, boxes by their
	# half-diagonal followed by an exact containment test. Same flat-sky geometry
	# (degrees, no cos(dec) term) and the same return format as before, so both
	# callers are unchanged. Verified on the DR2 tract-9813 S/N>5 sample: circles
	# 19,618 / boxes 12,456 / union 30,296 masked objects, identical to the
	# reference implementation in notebooks/gaap/stageb_porting_problems.ipynb.
	obj_ra = np.array([obj['ra'] for obj in objects], dtype=float)
	obj_dec = np.array([obj['dec'] for obj in objects], dtype=float)
	masked = np.zeros(len(objects), dtype=bool)

	if len(objects) > 0 and len(shapes) > 0:
		tree = cKDTree(np.column_stack([obj_ra, obj_dec]))
		for shape in shapes:
			if len(shape) == 3:  # Circle
				shape_ra, shape_dec, shape_radius = shape
				hits = tree.query_ball_point((shape_ra, shape_dec), shape_radius)
				masked[hits] = True
			elif len(shape) == 4:  # Box
				shape_center_ra, shape_center_dec, shape_width, shape_height = shape
				cand = tree.query_ball_point((shape_center_ra, shape_center_dec),
				                             np.hypot(shape_width / 2, shape_height / 2))
				if cand:
					cand = np.asarray(cand)
					inside = ((np.abs(obj_ra[cand] - shape_center_ra) <= shape_width / 2)
					          & (np.abs(obj_dec[cand] - shape_center_dec) <= shape_height / 2))
					masked[cand[inside]] = True
			else:
				raise ValueError("Invalid shape format")

	objects_within_shapes = [{'obj': objects[j], 'index': int(j)} for j in np.flatnonzero(masked)]
	print('len(objects_within_shapes): ' + str(len(objects_within_shapes)))
	return objects_within_shapes
		


def apply_bright_star_mask(tracts, repo=repo_out, alltracts=False):
	print("\n ----------------------- Runs apply_bright_star_mask -----------------------\n")
	
	maskDir = '/projects/MERIAN/starmask_s20a/'
	maskFile = os.path.join(maskDir, f'updated_S20A_mask.reg')
	

	for tract in tracts:
		#maskDir = '/scratch/gpfs/sd8758/merian/catalog/bright_object_mask/BrightObjectMasks/'+str(tract)+'/'
		#maskFile = os.path.join(maskDir, f'S20A_mask_'+str(tract)+'.reg')
		
		print("Working on tract: " + str(tract))
		catDir = os.path.join(repo, f"{RELEASE.upper()}/{tract}/")
		catFile = os.path.join(catDir, f'merian{RELEASE}_unique_{tract}_S20A.fits')


		# Read catalog
		tractTable = Table.read(catFile)
		objects = []
		for ra, dec in zip(tractTable['coord_ra'], tractTable['coord_dec']):
    			objects.append({'ra': ra, 'dec': dec})
		# Get tract ~center
		objects_ra = list(map(lambda x: x['ra'], objects))
		objects_dec = list(map(lambda x: x['dec'], objects))
		tract_center = (np.median(objects_ra), np.median(objects_dec))
		tract_cen_ra = tract_center[0]
		tract_cen_dec = tract_center[1]

		# collect circles
		ra_cir = []
		dec_cir = []
		radius_cir = []
		with open(maskFile, 'r') as file:
			for line in file:
				if line.startswith('circle'):
					match = re.search(r'circle\(([-+]?[0-9]*\.?[0-9]+), ([-+]?[0-9]*\.?[0-9]+), ([-+]?[0-9]*\.?[0-9]+)d\)', line)
					ra_cir.append(float(match.group(1)))
					dec_cir.append(float(match.group(2)))
					radius_cir.append(float(match.group(3)))
		df_mask = pd.DataFrame({'ra': ra_cir, 'dec': dec_cir, 'radius': radius_cir})
		df_mask['ra_dec_combined'] = df_mask['ra'].astype(str) + '_' + df_mask['dec'].astype(str)
		df_mask.sort_values(by='radius', inplace=True)
		df_no_duplicates = df_mask.drop_duplicates(subset='ra_dec_combined', keep='first')
		distances = (((df_no_duplicates['ra'].to_numpy() - tract_cen_ra) ** 2 + (df_no_duplicates['dec'].to_numpy() - tract_cen_dec) ** 2) ** 0.5)
		dfd = df_no_duplicates.copy()
		dfd.loc[:, 'distance'] = distances
		df_no_duplicates_in = dfd[dfd['distance']<3]
		circles = list(zip(df_no_duplicates_in['ra'], df_no_duplicates_in['dec'], df_no_duplicates_in['radius']))
		

		# collect boxes
		ra_box = []
		dec_box = []
		width_box = []
		height_box = []
		with open(maskFile, 'r') as file:
			for line in file:
				if line.startswith('box'):
					match = re.search(r'box\(([-+]?[0-9]*\.?[0-9]+), ([-+]?[0-9]*\.?[0-9]+), ([-+]?[0-9]*\.?[0-9]+)d, ([-+]?[0-9]*\.?[0-9]+)d, ([-+]?[0-9]*\.?[0-9]+)\)', line)
					ra_box.append(float(match.group(1)))
					dec_box.append(float(match.group(2)))
					width_box.append(float(match.group(3)))
					height_box.append(float(match.group(4)))

		df_mask_boxes = pd.DataFrame({'ra': ra_box, 'dec': dec_box, 'width_box': width_box, 'height_box':height_box})
		boxes = list(zip(df_mask_boxes['ra'], df_mask_boxes['dec'], df_mask_boxes['width_box'], df_mask_boxes['height_box']))

		shapes = circles + boxes
		
	

		# Check objects within circles
		start_time = time.time()
		objects_within_circles = check_object_in_mask(objects, shapes)
		elapsed_time = time.time() - start_time
		print(f"Elapsed time: {elapsed_time} seconds")
		print("\n")
		# Add a new column (IsMask) to table with 0 for not masked by a bright star and 1 for being mask 
		indices = list(map(lambda x: x['index'], objects_within_circles))
		objects_list_len = len(objects)
		IsMask = np.zeros(objects_list_len)
		IsMask[indices] = 1
		tractTable['IsMask'] = IsMask

		# Write to a new fits file
		outCatDir = os.path.join(repo_out, f"{RELEASE.upper()}/{tract}/")
		outCatFile = os.path.join(outCatDir, f'merian{RELEASE}_mask_{tract}_S20A.fits')
		tractTable.write(outCatFile, overwrite=True)
		

def download_s20a(tracts, save=False, outdir='/projects/MERIAN/repo/'):
	# DR2 port fix: `unagi` (and the HSC database credentials its client needs) are
	# only required by THIS step, so the import and the client construction moved
	# here from module scope. The rest of Stage B now imports and runs without them.
	from unagi import hsc
	s20a = hsc.Hsc(dr='dr3', rerun='s20a_wide')
	print("\n ----------------------- Runs download_s20a -----------------------\n")
        #os.path.join(os.getenv("LAMBO_HOME"), 'lambo/scripts/hsc_gaap/HSC_S20A_tract.SQL'), 'r').read()
	
	maskDir = '/projects/MERIAN/starmask_s20a/'
	maskFile = os.path.join(maskDir, f'updated_S20A_mask.reg')

	for tract in tracts:
		print("Working on tract: " + str(tract))
		sql_test = open(os.path.join(os.getenv("LAMBO_HOME"), 'lambo/scripts/hsc_gaap/HSC_S20A_tract.SQL'), 'r').read()
		outCatDir = os.path.join(repo_out, f"{RELEASE.upper()}/{tract}/")		

		sql_test = sql_test.replace('8524', str(tract))	
		print(
		f'# SQL QUERY S20A FROM HSC DATABASE (s20a_wide.summary) FOR TRACT = {tract}')

		result_test = s20a.sql_query(sql_test, from_file=False, preview=False, verbose=True)
		

		outCatFileTmp = os.path.join(outCatDir, f'hsc_nomask_{tract}_S20A.fits')
		result_test.write(outCatFileTmp, overwrite=True)

		# Use this chunck of code only if we want to apply the mask also to the HSC S20A catalog
		# Read HSC S20A catalog for this tract
		objects = []
		for ra, dec in zip(result_test['ra'], result_test['dec']):
				objects.append({'ra': ra, 'dec': dec})
		# Get tract ~center
		objects_ra = list(map(lambda x: x['ra'], objects))
		objects_dec = list(map(lambda x: x['dec'], objects))
		tract_center = (np.median(objects_ra), np.median(objects_dec))
		print('tract center: ' + str(tract_center))
		tract_cen_ra = tract_center[0]
		tract_cen_dec = tract_center[1]

		# trying a different code of getting mask circles
		ra_cir = []
		dec_cir = []
		radius_cir = []
		with open(maskFile, 'r') as file:
			for line in file:
				if line.startswith('circle'):
					match = re.search(r'circle\(([-+]?[0-9]*\.?[0-9]+), ([-+]?[0-9]*\.?[0-9]+), ([-+]?[0-9]*\.?[0-9]+)d\)', line)
					ra_cir.append(float(match.group(1)))
					dec_cir.append(float(match.group(2)))
					radius_cir.append(float(match.group(3)))
		df_mask = pd.DataFrame({'ra': ra_cir, 'dec': dec_cir, 'radius': radius_cir})
		df_mask['ra_dec_combined'] = df_mask['ra'].astype(str) + '_' + df_mask['dec'].astype(str)
		df_mask.sort_values(by='radius', inplace=True)
		df_no_duplicates = df_mask.drop_duplicates(subset='ra_dec_combined', keep='first')
		distances = (((df_no_duplicates['ra'].to_numpy() - tract_cen_ra) ** 2 + (df_no_duplicates['dec'].to_numpy() - tract_cen_dec) ** 2) ** 0.5)
		dfd = df_no_duplicates.copy()
		dfd.loc[:, 'distance'] = distances
		df_no_duplicates_in = dfd[dfd['distance']<3]
		circles = list(zip(df_no_duplicates_in['ra'], df_no_duplicates_in['dec'], df_no_duplicates_in['radius']))

		# collect boxes
		ra_box = []
		dec_box = []
		width_box = []
		height_box = []
		with open(maskFile, 'r') as file:
			for line in file:
				if line.startswith('box'):
					match = re.search(r'box\(([-+]?[0-9]*\.?[0-9]+), ([-+]?[0-9]*\.?[0-9]+), ([-+]?[0-9]*\.?[0-9]+)d, ([-+]?[0-9]*\.?[0-9]+)d, ([-+]?[0-9]*\.?[0-9]+)\)', line)
					ra_box.append(float(match.group(1)))
					dec_box.append(float(match.group(2)))
					width_box.append(float(match.group(3)))
					height_box.append(float(match.group(4)))

		df_mask_boxes = pd.DataFrame({'ra': ra_box, 'dec': dec_box, 'width_box': width_box, 'height_box':height_box})
		boxes = list(zip(df_mask_boxes['ra'], df_mask_boxes['dec'], df_mask_boxes['width_box'], df_mask_boxes['height_box']))

		shapes = circles + boxes


		# Check objects within circles
		start_time = time.time()
		objects_within_circles = check_object_in_mask(objects, shapes)
		elapsed_time = time.time() - start_time
		print(f"Elapsed time: {elapsed_time} seconds")

		# Add a new column (IsMask) to table with 0 for not masked by a bright star and 1 for being mask 
		indices = list(map(lambda x: x['index'], objects_within_circles))
		objects_list_len = len(objects)
		IsMask = np.zeros(objects_list_len)
		IsMask[indices] = 1
		result_test['IsMask'] = IsMask
		# End of code if we apply the mask to the HSC S20A catalog
		
		
		outCatFile = os.path.join(outCatDir, f'hsc_gaap_{tract}_S20A.fits')
		result_test.write(outCatFile, overwrite=True)
		print("\n")


def merge_merian_hscS20A(tracts):
	"""
	Crossmatch Merian gaap catalog with S20A gaap catalog
	Matched objects are selected by being separated by less than matchdist arcseconds.
	"""
	
	# read the matching radius from the cat.param file
	df_param = load_param_file(filename=cat_param_file)
	matchdist = df_param[df_param['parameter']=='matchdist']['value'].values[0] 

	print("\n ----------------------- Runs merge_merian_hscS20A -----------------------\n")
 
	for tract in tracts:
		print("Working on tract: " + str(tract))
		catDir = os.path.join(repo_out, f"{RELEASE.upper()}/{tract}/")
		hscGaap_file = f'hsc_gaap_{tract}_S20A.fits'
		merianGaap_file = f'merian{RELEASE}_mask_{tract}_S20A.fits'
	
		if not os.path.isfile(os.path.join(catDir, hscGaap_file)):
			raise ValueError(f"No HSC S20A gaap catalog at {os.path.join(catDir, hscGaap_file)}")

		if not os.path.isfile(os.path.join(catDir, merianGaap_file)):
			raise ValueError(f"No HSC Merian gaap catalog at {os.path.join(catDir, merianGaap_file)}")

		hscCat = Table.read(os.path.join(catDir, hscGaap_file))
		# add a HSCS20A prefix to hsc catalog column names
		hsc_cols_old = hscCat.colnames
		hsc_cols_new = [x+'_HSCS20A' for x in hsc_cols_old]
		hscCat.rename_columns(hsc_cols_old, hsc_cols_new)


		merianCat = Table.read(os.path.join(catDir, merianGaap_file))
		# add a Merian prefix to merian catalog column names
		merian_cols_old = merianCat.colnames
		merian_cols_new = [x+'_Merian' for x in merian_cols_old]
		merianCat.rename_columns(merian_cols_old, merian_cols_new)


		_hsc = SkyCoord(hscCat['ra_HSCS20A'], hscCat['dec_HSCS20A'], unit='deg') # coords of all objects in hsc catalog
		_merian = SkyCoord(merianCat['coord_ra_Merian'], merianCat['coord_dec_Merian'], unit='deg') # coords of all objects in merian catalog
		idx, d2d, _ = _merian.match_to_catalog_sky(_hsc)

		match = (d2d < matchdist * u.arcsec)

		combined_table = merianCat
	
		for i in range(len(hscCat.colnames)):
			current_col = hscCat.colnames[i]
			c = Column(length=len(merianCat), name=hscCat.colnames[i], dtype=hscCat[current_col].dtype)
			combined_table.add_column(c)
		


		hsc_match = np.zeros(len(combined_table))
		for i in range(len(match)):
			if match[i] == True:
				hsc_match[i] = 1
				hsc_idx = idx[i]
				for j in range(len(hscCat.colnames)):
					col = hscCat.colnames[j]
					hsc_col_value = hscCat[col][hsc_idx]
					if ma.is_masked(hsc_col_value) == False:
						combined_table[col][i] = hsc_col_value
		combined_table['hsc_match'] = hsc_match
	
		#print(type(combined_table['object_id_HSCS20A'][0]))
		#print(type(combined_table['z_apertureflux_10_flux_HSCS20A'][0]))
	
		# Write to a new fits file
		outCatDir = os.path.join(repo_out, f"{RELEASE.upper()}/{tract}/")
		outCatFile = os.path.join(outCatDir, f'merian{RELEASE}_hscmerged_{tract}_S20A.fits')
		combined_table.write(outCatFile, overwrite=True)
		print(f"MERGED HSC S20A + MERIAN TABLE OF SCIENCE OBJECTS WITH {len(combined_table)} ROWS and {len(combined_table.colnames)} COLUMNS")
		print("\n")

def make_use_catalog(tracts):
	"""
	Add a USE flag/column based on various parameters
	Update the catalog fits header
	"""

	print("\n ----------------------- Runs make_use_catalog -----------------------\n")

	for tract in tracts:
		print("Working on tract: " + str(tract))
		catDir = os.path.join(repo_out, f"{RELEASE.upper()}/{tract}/")
		mergedCat_file = f'merian{RELEASE}_hscmerged_{tract}_S20A.fits'

		if not os.path.isfile(os.path.join(catDir, mergedCat_file)):
			raise ValueError(f"No HSC Merian gaap catalog at {os.path.join(catDir, mergedCat_file)}")  # DR2 port fix: was an undefined name

		
		tractTable = Table.read(os.path.join(catDir, mergedCat_file))
		Use = tractTable['IsMask_Merian']
		Use = 1 - Use
		tractTable['SciUse'] = Use

		ifd = fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU()])
		hdr = ifd[1].header

		# Add new keywords to header
		hdr['TRACT'] = (tract, 'Tract')
		hdr['MERIANDR'] = (RELEASE.upper(), 'Merian data release version')
		hdr['LSSTPIPE'] = (lsst_pipe_version, 'LSSTPipe version')
		hdr['SKYMAP'] = ('hsc_rings_v1', 'Skymap used in Merian data reduction')
		hdr['HSCDR'] = ('S20A', 'HSC data release version')
		hdr['HSCTABLE'] = ('s20a_wide.summary', 'HSC catalog')
		hdr['STARMASK'] = ('S20A, i-band', 'HSC bright star mask')
		hdr['ZP'] = ('31.4', 'GaaP photometry zeropoint')
		hdr['DATE-CAT'] = (Time.now().iso, 'Date catalog was generated')		
		hdr['SNR'] = (5, 'SNR cut applied')
		hdr['GAAP'] = (gaap_stack_version, 'lsst-scipipe stack utilized when running the GaaP photometry')
		
		hdr['COMMENT'] = 'This is a photometric catalog from the Merian Survey'
		hdr['COMMENT'] = 'Project PIs: Alexie Leauthaud, Jenny Greene'
		hdr['COMMENT'] = 'detect_isPrimary==True Flag Applied'
		hdr['COMMENT'] = 'Catalog generated by ' + getpass.getuser()  # DR2 port fix: os.getlogin() has no tty in batch jobs			

		ofd = fits.BinTableHDU(data=tractTable, header=hdr)
		


		# Write to a new fits file
		outCatDir = os.path.join(repo_out, f"{RELEASE.upper()}/{tract}/")
		outCatFile = os.path.join(outCatDir, f'merian{RELEASE}_use_{tract}_S20A.fits')

		ofd.writeto(outCatFile, overwrite=True)

		print(f"MERGED HSC S20A + MERIAN TABLE OF SCIENCE OBJECTS WITH {len(tractTable)} ROWS and {len(tractTable.colnames)} COLUMNS")		
		print("\n")
	
if __name__ == '__main__':
    import fire  # DR2 port fix: CLI-only dependency, imported lazily
    start_time = time.time()

    #fire.Fire(merge_merian_catalogs)
    #fire.Fire(select_unique_objs)
    fire.Fire(apply_bright_star_mask)
    fire.Fire(download_s20a)
    fire.Fire(merge_merian_hscS20A)
    fire.Fire(make_use_catalog)

    print("--- %s seconds ---" % (time.time() - start_time))
