import datetime as dt
from io import FileIO
from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd
from matplotlib import colors
from scipy.signal import welch

from junopy.utils import misc

NUM_ITEMS_WAVEFORM = 6144


class WavesBurstData:
    def __init__(
        self,
        start: dt.datetime | None = None,
        stop: dt.datetime | None = None,
        filename: Path | None = None,
    ):
        """
        Class to parse data from the Waves instrument.

        Args:
            start (dt.datetime | None): Start time for observations.
            stop (dt.datetime | None): Stop time for observations.
            filename (Path | None): Name of the data file to be read.
        """
        if filename:
            self.filename = filename
            self._read_waves_burst_file(start=start, stop=stop)

    def _read_waves_burst_file(
        self, start: dt.datetime | None, stop: dt.datetime | None
    ):
        """
        Method to read in the binary .DAT files.
        Only reads in the .DAT file between start and stop if they are provided.
        """
        with open(self.filename, "rb") as f:
            header = WavesBurstData.__read_header_burst_mode(f)
            times = []
            records_info = []
            records_waveform = []

            while True:
                info = WavesBurstData.__read_record_info(f)

                if info is None:
                    # No record info could only mean we have reached the end of the file.
                    break

                # Check times.
                # print(info)
                # print(info["TrigScet"].strip().decode("UTF-8"))
                current_time = dt.datetime.strptime(
                    info["TrigScet"][0].strip().decode("UTF-8"), "%Y-%jT%H:%M:%S.%f"
                )

                num_samples_waveform = info["NumAmplitudes"][0]
                waveform_format = np.dtype(("f", (num_samples_waveform,)))

                # Check time and compare with start and stop
                if start and current_time < start:
                    # Skip the waveform read, here '1' means current pointer position.
                    f.seek(4 * NUM_ITEMS_WAVEFORM, 1)
                    continue

                if stop and current_time > stop:
                    # If we have gone beyond what is required, we can close the file.
                    break

                waveform = np.frombuffer(
                    f.read(4 * num_samples_waveform), dtype=waveform_format
                )

                # If the NumAmplitudes value is not 6144 (i.e. the "VALUE") in the PDS .LBL file,
                # it means that fill values of zeros are present. These need to be skipped.
                if info["NumAmplitudes"] != NUM_ITEMS_WAVEFORM:
                    f.seek((NUM_ITEMS_WAVEFORM - info["NumAmplitudes"]) * 4, 1)

                records_info.append(info)
                records_waveform.append(waveform)

        self.metadata = header
        df = pd.concat([pd.DataFrame(data) for data in records_info])
        df["Waveform"] = records_waveform

        df["Channel"] = df["Channel"].apply(lambda x: x.strip().decode("UTF-8"))
        df["TrigScet"] = df["TrigScet"].apply(lambda x: x.strip().decode("UTF-8"))
        df["time"] = df["TrigScet"].apply(
            lambda x: dt.datetime.strptime(x, "%Y-%jT%H:%M:%S.%f")
        )
        df.set_index("time", inplace=True)

        self.channels = df["Channel"].unique()
        self.data_raw = {}
        for channel in self.channels:
            self.data_raw[channel] = df.loc[df["Channel"] == channel, :].copy()

    @staticmethod
    def __read_header_burst_mode(f: FileIO, HEADER_BYTES_TOTAL=135) -> np.ndarray:
        """
        Reads in the header present at the beginning of the Waves Burst-mode binary data file. The
        header is max. 135 bytes in length.
        """
        numpy_header_dtype_names = [
            "RecordLength",
            "SessionStartSclk",
            "SessionStartScet",
            "QFactorSclk",
            "QFactorScet",
            "ProcessingSclk",
            "ProcessingScet",
            "QFactor",
            "SessionStopSclk",
            "SessionStopScet",
        ]

        # fmt: off
        numpy_header_formats = [
            "I", "d", "S23", "d", "S23", "d", "S23", "?", "d", "S23",
        ]

        # This is "START_BYTE" - 1 in the .LBL file.
        numpy_header_byte_offsets = [
            0, 4, 12, 36, 44, 68, 76, 100, 104, 112,
        ]
        # fmt: on

        numpy_header_dtype = np.dtype(
            {
                "names": numpy_header_dtype_names,
                "formats": numpy_header_formats,
                "offsets": numpy_header_byte_offsets,
                "itemsize": HEADER_BYTES_TOTAL,
            }
        )

        header = np.frombuffer(f.read(HEADER_BYTES_TOTAL), dtype=numpy_header_dtype)[0]
        f.read(header["RecordLength"] - HEADER_BYTES_TOTAL)
        return header

    @staticmethod
    def __read_record_info(
        f: FileIO,
        NUM_BYTES_RECORD_INFO: int = 76,
    ):
        numpy_recordinfo_dtype_names = [
            "Channel",
            "TrigSclk",
            "TrigScet",
            "NoiseReductionOn",
            "NoiseReductionApplied",
            "CalVerAmp",
            "ClippedFraction",
            "SamplingInterval",
            "NumAmplitudes",
        ]

        # fmt: off
        numpy_recordinfo_formats = [
            'S14', 'd', 'S23', '?', '?', 'B', 'f', 'f', 'I',
        ]

        numpy_recordinfo_byte_offsets = [
            0, 16, 24, 48, 49, 50, 60, 64, 72,
        ]

        numpy_recordinfo_dtype = np.dtype(
            {
                "names": numpy_recordinfo_dtype_names,
                "formats": numpy_recordinfo_formats,
                "offsets": numpy_recordinfo_byte_offsets,
                "itemsize": NUM_BYTES_RECORD_INFO,
            }
        )
        # fmt: on

        buffer = f.read(numpy_recordinfo_dtype.itemsize)
        if len(buffer) == 0:
            # End of file, nothing to read.
            return None
        else:
            return np.frombuffer(buffer, dtype=numpy_recordinfo_dtype)

    def calculate_power_spectral_density(self, num_fft=2**16):
        self.frequencies = {}
        self.psd = {}
        for channel in self.channels:
            data = np.concat(self.data_raw[channel].loc[:, "Waveform"].values)
            freq, psd = welch(
                data,
                fs=1.0 / self.data_raw[channel]["SamplingInterval"].iloc[0],
                nfft=num_fft,
            )
            self.frequencies[channel] = freq
            self.psd[channel] = pd.DataFrame(
                index=self.data_raw[channel].index, data=psd
            )

        # self.psd = pd.DataFrame(index=self.data_raw.index, names=["PSD"])
        # data = np.concat(self.psd[], axis=0)
        # self.frequencies = {}
        # self.psd = {}
        # for channel in self.channels:
        #     freqs, psd = welch(
        #         data,
        #         fs=1.0 / self.records_info[channel][0]["SamplingInterval"],
        #         nfft=num_fft,
        #     )
        #     self.frequencies[channel] = freqs
        #     self.psd[channel] = pd.DataFrame(index=self.times, data=psd)

    def plot(
        self,
        ax: mpl.axes.Axes,
        channel: str | None = None,
        freq_low: float | None = None,
        freq_high: float | None = None,
        vmin: float | None = None,
        vmax: float | None = None,
        use_log_scale: bool = True,
        cmap: str = "plasma",
        zorder: int = 1,
        show_colorbar: bool = True,
        cbar_label: str = "",
        **kwargs,
    ) -> mpl.axes.Axes:
        """
        Plot Waves-Survey Spectra  (Freq vs time).

        Args:
            ax (mpl.Axes): The matplotlib axes on which to make this plot.
            freq_low (float): The lowest frequency to plot (Hz).
            freq_high (float): The higher frequency to plot (Hz).
            vmin (Optional[float]): The lowest PSD on the colorbar.
            vmax (Optional[float]): The highest PSD on the colorbar.
            use_log_scale (bool): Whether to use log scale on the Y axis.
            cmap (str): Colormap to use for the plot.
            zorder (int): Z-order for the plot.
            show_colorbar (bool): Whether to show the colorbar.
            cbar_label (str): Label for the color bar.
            **kwargs: Other arguments to pass to `plt.pcolormesh`
        """
        if channel is None:
            channel = self.channels[0]

        times = np.array(self.psd[channel].index)
        delta_t = times[1] - times[0]
        time_bins = times - delta_t
        time_bins = np.append(time_bins, time_bins[-1] + (time_bins[1] - time_bins[0]))

        dlog_freq = self.frequencies[channel][1] - self.frequencies[channel][0]
        freq_bins = self.frequencies[channel] - dlog_freq
        freq_bins = np.append(freq_bins, freq_bins[-1] + dlog_freq)

        z = self.psd[channel]

        if not vmin:
            vmin = misc.get_percentile(z, 1)
        if not vmax:
            vmax = misc.get_percentile(z, 99)

        norm = colors.LogNorm(vmin=vmin, vmax=vmax)

        cmap = mpl.colormaps.get_cmap(cmap)
        cmap.set_bad(color="0.5")

        mp = ax.pcolormesh(
            time_bins, freq_bins, z.T, norm=norm, cmap=cmap, zorder=zorder
        )

        ax.set_ylim([freq_bins[0], freq_bins[-1]])

        if show_colorbar:
            bbox = ax.get_position()
            cax = ax.figure.add_axes(
                [bbox.x1 + 0.01, bbox.y0, 0.02, 0.8 * (bbox.y1 - bbox.y0)]
            )
            cbar = ax.figure.colorbar(mp, cax=cax)
            cbar.set_label(cbar_label)

        return ax
