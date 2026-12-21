# midas2smol

Codes for unpacking MIDAS files directly to SMOL event list files (a minimal-filesize data format used in my [sort codes](https://github.com/e-j-w/GreasySortCodes)). Various bugs are known and the code is an active warzone, user beware.

The GRIFFIN unpacker `griffin2smol` is based on [grif-replay](https://github.com/GRIFFINCollaboration/grif-replay) by Chris Pearson and Adam Garnsworthy, with my own amateur hour modifications. The yield station unpacker `yield2smol` is based on code provided by P. Kunz.

## Usage

Compile the codes using `make -j`.

Some optional sort codes require the [ROOT framework](https://root.cern.ch/) to be installed. To skip these, run `make no_root -j`.

### Unpacking MIDAS files

#### GRIFFIN

```
griffin2smol midas_file output_SMOL_file config_json
```
- `midas_file` should be the path to the first subrun (eg. `run29623_000.mid`).
- `output_SMOL_file` is the event list file to save to disk, which should have the `.smol` file extension.
- `config_json` is the configuration file (in the same JSON format used by grif-replay) which contains pileup correction parameters etc. If no configuration file is specified, the default filename `last.json` is assumed. If the specified configuration file doesn't exist, it will be created.

#### Yield station

```
yield2smol midas_file output_SMOL_file calibration_xml
```

- `midas_file` should be an uncompressed (non-gzipped) .mid file.
- `output_SMOL_file` is the event list file to save to disk, which should have the `.smol` file extension.
- `calibration_xml` should follow the yield station convention, in XML format with each calibration coefficient on a separate line in the format `<Double_t v="1.48378"/>` with 3 coefficients per channel (const, lin, quad), specified in the same channel order as the ADC.

The data format for output SMOL event lists is specfied in [smol-format.h](common/smol-format.h).

## Differences from grif-replay

ie. why this is in a separate repo:

- Input and output files are specified using the command line.
- Output is an event list file rather than histograms. The intention is to process these event lists using other [sort codes](https://github.com/e-j-w/GreasySortCodes).
- Addback removed (to be handled by downstream sortcodes).
- grif-angle code removed (to be handled by downstream sortcodes).
- All detector types other than GRIFFIN and BGO were removed (not supported in event list files for now).

## Known issues
- Number of sorted events is not fully consistent each time the code is run.
- Timing is seemingly not consistent with GRSISort, though seems ok for the most part.
