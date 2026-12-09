This package is for calculating surface elevations based o Cryosat-2 L1B data.  The best-developed part of it, so far, is the scripts/proc_L1_file.py, which can use the information in a CS2 file, together with an external DEM, to estimate elevations both in POCA (point of closest approach) and swath mode.  All of this work is inspired by the work of Laurence Gray, particularly his 2013 paper, "Interferometric swath processing of Cryosat data for glacial ice topography."


https://doi.org/10.5194/tc-7-1857-2013



## GeoParquet archives

The POCA and swath elevations can also be collected into GeoParquet archives in the
format of the altimetryData repository (`https://github.com/SmithB/altimetryData`), and
read with `altimetryData.read.read_box`.  The scripts need altimetryData importable
(installed, or on PYTHONPATH).  `CS2_proc/archive.py` describes the layout:

    {root}/granules.parquet                                    L1b files: inventory + processing results
    {root}/CS2_POCA/native/data/CS2_POCA_native_{region}_{year}.parquet
    {root}/CS2_swath/reduced/data/CS2_swath_reduced_{region}_{year}.parquet
    {root}/README.md, {root}/database_format.md                 what is there, time and frames, reading

with region `Arctic` (EPSG:3413, the North L1b files) or `AA` (EPSG:3031, South).  Each
L1b file is a granule with a fixed `granule_id`; `source_index` is the 20-Hz record of
the point.  Heights are moved from the L1b frame (ITRF2014) to ITRF2020 (`dh_frame`, a
few mm) and `delta_time` is GPS seconds since 2018-01-01, as for ICESat-2 (from the L1b
`time_20_ku`, TAI seconds since 2000, minus 568080037 s).  Besides the CS2_proc fields,
each point has `abs_orbit`, `ascending`, `ambiguity` (-1, 0, 1), and `ambiguity_margin`.

The time conventions (leap seconds, year files, conversions to UTC and to decimal years,
the source of the times) are written as `time` in every data file's `altimetry_data`
metadata and in each `manifest.json`, and summarized in `{root}/README.md`.  The per-file
HDF5 output and tiles also have `time`, a decimal year: 2000 + UTC seconds since 2000-01-01
(leap seconds not counted) / 365.25 days, as in altimetryFit
(`altimetryData.timeref.decimal_year_utc`).  Output written before 2026-12-08 counted TAI
seconds instead, so its `time` is 34-37 s later (altimetryFit converts it).

    # 1. inventory the L1b directories (rerun to add new files; ids never change)
    python scripts/make_CS2_granule_table.py

    # 2. process every granule into partitions under {root}_work (rerun to resume)
    python scripts/proc_CS2_archive.py --config default_args/archive_config.json --workers 48

    # 3. assemble each region/year once all its granules are processed
    python scripts/build_CS2_archive.py

    # rewrite only the manifests and README.md (e.g. after a documentation change)
    python scripts/build_CS2_archive.py --docs_only

The default root is `/Volumes/ice1/ben/CS2_data/baseline_E/parquet`.  The DEMs and
processing options in the config file are fixed for an archive when step 2 first runs
(`{root}_work/config.json`).  Steps 2 and 3 refuse to run from uncommitted or unpushed
code (in CS2_proc, and for step 3 in altimetryData) unless `--allow_dirty` is given; the
commits are recorded in the status files, the data files, and the manifests.

In altimetryFit, give the archive in the geoIndex json file as
`"CS2_archive": {"root": "/Volumes/ice1/ben/CS2_data/baseline_E/parquet", "region": "AA"}`.
