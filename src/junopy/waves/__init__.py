import datetime as dt

from junopy import index

from .waves_burst import WavesBurstData as WavesBurstData
from .waves_survey import WavesSurveyData as WavesSurveyData


def get_waves_data_for_date(
    date: dt.datetime,
    start: dt.datetime | None = None,
    stop: dt.datetime | None = None,
    data_type: str = "survey",
    do_download_index_file: bool = False,
) -> tuple[
    WavesSurveyData | WavesBurstData | None, WavesSurveyData | WavesBurstData | None
]:
    """
    Get the electric and magnetic field data from the Waves survey dataset.

    Args:
        start (dt.datetime): Start time for the observations.
        stop (dt.datetime): Stop time for the observations.
        data_type (str): "survey" or "burst" (depending on the mode)
        do_download_index_file (bool): Whether to download the index file or not.

    Returns:
        electric_spectra (WavesSurveyData | None): The electric field spectra.
        magnetic_spectra (WavesSurveyData | None): The magnetic field spectra.
    """

    # data_folder = config.ConfigVars.get("WAVES_SURVEY_DATA_DIR")

    if not start:
        start = dt.datetime(date.year, date.month, date.day, 0, 0, 0, 1)
    if not stop:
        stop = dt.datetime(date.year, date.month, date.day, 23, 59, 59, 99999)

    if "survey" not in data_type.lower() and "burst" not in data_type.lower():
        raise Exception("Waves data_type needs to be either 'survey' or 'burst'.")

    waves_index = index.IndexFile(
        dataset="waves-" + data_type.lower(),
        do_download=do_download_index_file,
    )
    waves_files = waves_index.get_files_between_dates(
        start,
        stop,
        do_download=True,
        sid=data_type.upper(),
    )

    waves_files = [
        f.with_suffix(".hdf5") if f.with_suffix(".hdf5").exists() else f
        for f in waves_files
    ]

    for wfile in waves_files:
        if "survey" in data_type.lower():
            is_hdf = wfile.suffix.lower() == ".hdf5"
            if "_E_" in str(wfile):
                waves_psd_electric = WavesSurveyData(
                    filename=wfile, start=start, stop=stop, is_hdf=is_hdf
                )
            else:
                waves_psd_magnetic = WavesSurveyData(
                    filename=wfile, start=start, stop=stop, is_hdf=is_hdf
                )
        elif "burst" in data_type.lower():
            if "_E_" in str(wfile):
                waves_psd_electric = WavesBurstData(
                    filename=wfile,
                    start=start,
                    stop=stop,
                )
            else:
                waves_psd_magnetic = WavesBurstData(
                    filename=wfile,
                    start=start,
                    stop=stop,
                )
            pass

    return waves_psd_electric, waves_psd_magnetic
