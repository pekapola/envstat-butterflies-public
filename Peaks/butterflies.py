import pandas as pd
import math
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import find_peaks

from functools import cached_property
from collections import defaultdict, Counter
from typing import Literal

from tqdm import tqdm
import sys
import threading
import itertools
import time

class Butterflies:
    '''
    Parent class for dataset-level preparation, calculation and plotting.

    Attributes
    ----------
    df : pandas.DataFrame
        The dataset as a pandas.DataFrame object
    st : pandas.DataFrame
        The species attributes (state table) as a pandas.DataFrame object

    dataset : Butterflies
        Parental object where the dataset is read and preprocessed.

    Notes
    -----
    The class works as a parent class for class SiteYear. Attribute st experimental, might delete later.

    See Also
    --------
    SiteYear : Child class for siteyear-level workflow.
    '''
    def __init__(self, DATA_PATH, DF_FILE, ST_FILE, TT_FILE, *, PEAKS_FILE=None):
        self.DATA_PATH = DATA_PATH

        self.DF_PATH = DATA_PATH + DF_FILE
        self.ST_PATH = DATA_PATH + ST_FILE
        self.TT_PATH = DATA_PATH + TT_FILE
        self.PEAKS_PATH = DATA_PATH + PEAKS_FILE if PEAKS_FILE is not None else None

        DF = pd.read_table(self.DF_PATH, sep=',')
        ST = pd.read_table(self.ST_PATH, sep=',', index_col=0)
        TT = pd.read_table(self.TT_PATH, sep=',', index_col=0)
        self.peaks_df = pd.read_table(self.PEAKS_PATH, sep=',', index_col=['Species', 'SiteID', 'Year']) if self.PEAKS_PATH is not None else None

        # Prepare the REC data
        self.df = self.__prepare_df(DF)
        
        # Prepare the state table
        self.st = self.__prepare_st(ST)

        # Mapping site id -> site name
        self.sitenames = self.df[['SiteID_0', 'SiteName']].drop_duplicates().set_index('SiteID_0')['SiteName'].sort_index().to_dict()

        # SiteYear cache to make the algorithm run faster (increses memory usage though)
        self._siteyear_cache = {}

        # Mapping species -> max number of peaks (~voltinism)
        self.n_peaks = TT['Vol_maxFIN']

        self.df_species = set(self.df['Species'])
        self.tt_species = set(self.n_peaks.index)

        if len(self.df_species - self.tt_species) > 0:
            print('Note: Species names in the dataset but not in the traits table:')
            for species in self.df_species - self.tt_species:
                print(species)

            print('\n')

        if len(self.tt_species - self.df_species) > 0:
            print('Note: Species names in the traits table but not in the dataset:')
            for species in self.tt_species - self.df_species:
                print(species)

        # Mapping n_peaks -> effort requirements for a siteyear (no requirements by default)
        self.effort_req = {1: {'at_latest': 365, 'earliest': 0, 'days_th': 0}, # 0 ./.\. 365
                           2: {'at_latest': 365, 'earliest': 0, 'days_th': 0}, # 130 ./.\../.\. 250
                           3: {'at_latest': 365, 'earliest': 0, 'days_th': 0} # 130 ./.\../.\../.\. 250
                           }
    
    def __prepare_df(self, df: pd.DataFrame):
        # Drop unnecessary columns
        df = df.drop(columns=['DatasetID', 'DatasetTitle', 'SampleEvent'])
        
        # Add DateTime column
        df['Date'] = pd.to_datetime(df[['Year', 'Month', 'Day']])
        df['Doy'] = df['Date'].dt.dayofyear
        
        # Extract the transect and the line IDs
        df['SiteID_0'] = df['SiteID'].str.extract(r'([^_]+)').astype(int)
        df['LineID'] = df['SiteID'].str.extract(r'([^_]+)$')
        df['LineID'] = pd.to_numeric(df['LineID'], errors='coerce')
        df['LineID'] = df['LineID'].fillna(0).astype(int) # NA LineID is now 0
        
        df = df.drop(columns='SiteID')
        
        return df
    
    def __prepare_st(self, st: pd.DataFrame):
        # Convert binary columns to int32
        st = st.convert_dtypes()

        # print(st[['WSp_Ts_male_min', 'WSp_Ts_male_max', 'WSp_Ts_female_min', 'WSp_Ts_female_max']].dtypes)
        # ^ these should be floats...
        st[['WSp_Ts_male_min', 'WSp_Ts_male_max', 'WSp_Ts_female_min', 'WSp_Ts_female_max']] = st[['WSp_Ts_male_min', 'WSp_Ts_male_max', 'WSp_Ts_female_min', 'WSp_Ts_female_max']].astype('Float64')

        # print(st[['FoL_HR_min', 'FoL_HR_max', 'FoL_Ten_min', 'FoL_Ten_max']].dtypes)
        # ^ these aswell......
        st[['FoL_HR_min', 'FoL_HR_max', 'FoL_Ten_min', 'FoL_Ten_max']] = st[['FoL_HR_min', 'FoL_HR_max', 'FoL_Ten_min', 'FoL_Ten_max']].astype('Float64')

        st = st.drop(columns=['X', 'X.1', 'X.2']) # remove weird NA columns from the end
        
        return st
    
    def years(self, siteid: int):
        '''
        Return a numpy.ndarray of observation years for a given site.
        '''
        mask = self.df['SiteID_0']==siteid
        return self.df.loc[mask]['Year'].drop_duplicates().to_numpy(dtype='int')

    def get_siteyear(self, siteid, year):
        '''
        Returns a SiteYear object, but checks if it was accessed already somewhere to decrease the amount of repeated slicing of the original data.
        '''
        key = (siteid, year)
        sy = self._siteyear_cache.get(key)
        if sy is None:
            sy = SiteYear(siteid, year, self)
            self._siteyear_cache[key] = sy
        return sy
    
    def plot_all_years_grid(self,
                            species: str,
                            n_peaks: int,
                            *,
                            siteid: int=None,
                            plot_peaks: Literal[True, False, 'differ']=True,
                            which: Literal['O', 'S']='S',
                            sharey: bool=False,
                            **kwargs):
        '''
        Plots all time series from a given site to a grid.

        Parameters
        ----------
        species : str
            Name of the species.
        n_peaks : int
            Maximum number of peaks expected to be found. (~voltinism)
        siteid : int, optional
            The site id that identifies the records to the specific site in the dataset.
            Default is None, so sites that survive Butterflies.filter_siteyears and where the species was observed will be plotted
        years : np.ndarray, optional
            Which observation years to be plotted. Default is None, so all years will be plotted.
        plot_peaks : {True, False, 'differ'}, optional
            Should the peaks be plotted as well. Default is True. If plot_peaks == 'differ',
            only the plots where the original and the smoothed peaks differ are plotted.
        **kwargs : dict
            Keyword-arguments passed to Peaks.detect_peaks()
        
        See Also
        --------
        Butterflies.filter_siteyears
            Filter siteyears by effort.
        Peaks.detect_peaks
            Detect peaks in the species' daily abundance time series data.

        '''

        siteyears = defaultdict(list)

        if siteid is None:
            siteyear_tuples = self.filter_siteyears(**self.effort_req[self.n_peaks[species]])

            for site, year in siteyear_tuples:
                siteyears[site].append(year)
        else:
            siteyears[siteid] = list(self.years(siteid))

        siteyears = {
            siteid: years
            for siteid in siteyears
            if (years := [sy for year in siteyears[siteid]
                if species in (sy := self.get_siteyear(siteid, year)).species
                ])
                }

        for sid, sys in siteyears.items():
            
            n = len(sys)
            if n == 0:
                return
        
            ncols = min(5, max(1, math.ceil(math.sqrt(n))))
            nrows = math.ceil(n / ncols)
            fig, axes = plt.subplots(nrows, ncols, figsize=(5*ncols, 4*nrows), squeeze=False, constrained_layout=True)
            axes = axes.flatten()

            fig.suptitle(
                f'{self.sitenames[sid]} ({sid}): {species}',
                va='bottom',
                fontsize=16
                )

            for ax, sy in zip(axes, sys):
                sp = Species(species, sy)
                sp.plot(ax=ax)
                if plot_peaks:
                    peaks = Peaks(sp, n_peaks)
                    peaks.detect_peaks(**kwargs)
                    peaks.plot_peaks(which)
                    if peaks.differ and plot_peaks == 'differ':
                        ax.clear()
                        ax.axis('off')

            if sharey:
                ymin = min(ax.get_ylim()[0] for ax in axes)
                ymax = max(ax.get_ylim()[1] for ax in axes)

                for ax in axes:
                    ax.set_ylim(ymin, ymax)

            for j in range(len(sys), len(axes)):
                axes[j].axis('off')

            handles, labels = max(
                (ax.get_legend_handles_labels() for ax in axes),
                key=lambda x: len(x[0])
            )
            by_label = dict(sorted(zip(labels, handles), key=lambda x: x[0]))

            fig.legend(
                handles=by_label.values(),
                labels=by_label.keys(),
                loc='center right',
                bbox_to_anchor=(1.05, 0.5)
                )

            fig.supxlabel('doy')
            fig.supylabel('daily abundance')
    
    def plot_all_years(self, siteid: int, species, *, years: np.ndarray=None):
        '''
        Plots all time series from a given site to one plot
        '''
        yrs = self.years(siteid) if years is None else years
        siteyears = [self.get_siteyear(siteid, year) for year in yrs]
        
        n = len(siteyears)

        fig, ax = plt.subplots(constrained_layout=True)
        
        SiteName = self.df.loc[self.df['SiteID_0'] == siteid, 'SiteName'].iloc[0]
        
        fig.suptitle(
            f'{SiteName} ({siteid}): {species}',
            va='bottom',
            fontsize=16
        )

        xlims = []
        ylims = []

        for sy in siteyears:
            if species in sy.species:
                sp = Species(species, sy)
                sp.plot(ax=ax)
                ax.set_title(None)

                xlims.append(min(100, sp.t.min()-5))
                xlims.append(max(300, sp.t.max()+5))
                ylims.append(max(20 / sp._total, sp.y.max()))

        ax.set_xlim((min(xlims), max(xlims)))
        ax.set_ylim((0, 0.75*max(ylims)))

        ax.set_xlabel('doy')
        ax.set_ylabel('daily abundance')
    
    @cached_property
    def effort(self):
        '''
        The effort table for all siteyears.

        Notes
        -----
        This is saved as a cached property, i.e. calculated once when needed and saved as cached.
        This is due to the calculations being somewhat time-intensive because of the multiple aggregations.
        '''
        grouped = self.df.groupby(['SiteID_0', 'Year'])
        stats = grouped.agg(
            Days_visited = ('Date', 'nunique'),
            First_visit = ('Date', lambda ts: ts.min().dayofyear),
            Last_visit = ('Date', lambda ts: ts.max().dayofyear),
            Seasonal_center = ('Date', lambda ts: ts.drop_duplicates().sort_values().dt.dayofyear.mean()),
            Seasonal_spread = ('Date', lambda ts: ts.drop_duplicates().sort_values().dt.dayofyear.std()),
            Mean_gap = ('Date', lambda ts: ts.drop_duplicates().sort_values().diff().mean().total_seconds() / (24 * 60 * 60)),
            Median_gap = ('Date', lambda ts: ts.drop_duplicates().sort_values().diff().median().total_seconds() / (24 * 60 * 60)),
            Sd_gap = ('Date', lambda ts: ts.drop_duplicates().sort_values().diff().std().total_seconds() / (24 * 60 * 60)),
            Max_gap = ('Date', lambda ts: ts.drop_duplicates().sort_values().diff().max().total_seconds() / (24 * 60 * 60)),
        )
    
        stats['Coverage'] = stats['Days_visited'] / (stats['Last_visit'] - stats['First_visit'] + 1)
        stats['CV_gap'] = stats['Sd_gap'] / stats['Mean_gap']
    
        return stats
    
    def filter_siteyears(self,
                         at_latest: int=130,
                         earliest: int=250,
                         days_th: int=9,
                         **kwargs):
        '''
        Returns a list of tuples (siteid, year) that satisfy the condition defined below.

        Parameters
        ----------
        at_latest : int, default=130
            The threshold for the time (doy) of the latest start of the sampling period.
        earliest : int, default=250
            The threshold for the time (doy) of the earliest end of the sampling period.
        days_th : int, default=9
            The minimum threshold for the length of the sampling period.
        '''
        mask = ((self.effort['First_visit'] <= at_latest)
                & (self.effort['Last_visit'] >= earliest)
                & (self.effort['Days_visited'] >= days_th)
                )
            
        return self.effort.index[mask].values

    def filter_siteyears_pairwise(self,
                                  at_latest: int=130,
                                  earliest: int=250,
                                  days_th: int=9,
                                  **kwargs):

        effort = self.effort

        years = effort.index.get_level_values('Year').to_series(index=effort.index)

        g = years.groupby(level='SiteID_0')

        next_year = g.shift(-1)

        # Is the following row the consecutive year?
        consecutive = (next_year - years) == 1

        # Values from year n
        last_ok = effort['Last_visit'] >= earliest
        days_ok = effort['Days_visited'] >= days_th

        # Values from year n+1
        first_ok_next = (
            effort['First_visit']
            .groupby(level='SiteID_0')
            .shift(-1)
            <= at_latest
        )

        days_ok_next = (
            effort['Days_visited']
            .groupby(level='SiteID_0')
            .shift(-1)
            >= days_th
        )

        # Pair validity, indexed by year n
        pair_ok = (
            consecutive
            & last_ok
            & days_ok
            & first_ok_next
            & days_ok_next
        )

        pair_ok_prev = pair_ok.groupby(level='SiteID_0').shift(1, fill_value=False)

        # Include both members of each valid pair.
        # Note! Because we include both, if you're checking why one siteyear
        # didn't pass the filtering, you'd always have to check the previous
        # year aswell.
        mask = pair_ok | pair_ok_prev

        filtered = effort.loc[mask].copy()

        # Build YearPair for each surviving row. A row can be the start of a pair,
        # the end of a pair, or (if data is fully consecutive) both — so it may
        # need to appear under two different YearPair values.

        starts = filtered.loc[pair_ok.reindex(filtered.index, fill_value=False)].copy()
        starts['YearPair'] = list(zip(
            starts.index.get_level_values('Year'),
            starts.index.get_level_values('Year') + 1
        ))

        ends = filtered.loc[pair_ok_prev.reindex(filtered.index, fill_value=False)].copy()
        ends['YearPair'] = list(zip(
            ends.index.get_level_values('Year') - 1,
            ends.index.get_level_values('Year')
        ))

        out = pd.concat([starts, ends])
        out = out.set_index('YearPair', append=True)

        out = out.sort_index()

        # Returns (SiteID, Year, YearPair)-triplets
        return out.index

    def generate_peaks_csv(self,
                           winters: bool=False,
                           **kwargs):
        
        valid_species = self.n_peaks.loc[self.n_peaks.notna() & (self.n_peaks.mod(1) == 0)].to_dict()
        valid_species = {key: int(value) for key, value in valid_species.items()}

        print('The following species have non-integer value for number of peaks:')
        for species, n_peaks in self.n_peaks.to_dict().items():
            if species not in valid_species:
                print(f'{species} ({n_peaks})')
        print('These are ignored in the dataset.')
        print('\n')

        species_per_vol = Counter(valid_species.values())

        filtered_siteyears = defaultdict(dict)
        for i in [1, 2, 3]:
            siteyears = defaultdict(list)
            if winters:
                siteyear_triplets = self.filter_siteyears_pairwise(**self.effort_req[i])

                for site, year, yearpair in siteyear_triplets:
                    siteyears[site].append((year, yearpair))

            else:
                siteyear_tuples = self.filter_siteyears(**self.effort_req[i])

                for site, year in siteyear_tuples:
                    siteyears[site].append(year)

            filtered_siteyears[i] = siteyears

        total = sum(
            species_per_vol[vol]
            * sum(len(ys) for ys in filtered_siteyears[vol].values())
            for vol in species_per_vol
        )

        self.rows = []

        if not winters:
            with tqdm(total=total, unit=' siteyears') as pbar:
                for i, (species, n_peaks) in enumerate(valid_species.items(), start=1):
                    pbar.set_description(f'[{i}/{len(valid_species)}] {species}')

                    for sid, ys in filtered_siteyears[n_peaks].items():
                        for year in ys:
                            sy = self.get_siteyear(sid, year)

                            if species not in sy.species:
                                pbar.update()
                                continue

                            sp = Species(species, sy)
                            peaks = Peaks(sp, n_peaks)
                            self.rows += peaks.generate_peaks(**kwargs)

                            pbar.update()

            self.peaks_df = pd.DataFrame(self.rows).set_index(['Species', 'SiteID', 'Year']).sort_index()
            self.peaks_df = self.peaks_df.join(self.n_peaks, on='Species')

            self.peaks_df.to_csv(self.DATA_PATH + 'peaks_raw.csv', index=True)

            print(f'Data saved to {self.DATA_PATH}peaks_raw.csv')

        else:
            with tqdm(total=total, unit=' siteyears') as pbar:
                for i, (species, n_peaks) in enumerate(valid_species.items(), start=1):

                    pbar.set_description(f'[{i}/{len(valid_species)}] {species}')

                    for sid, ys in filtered_siteyears[n_peaks].items():
                        years = [year for year, _ in ys]
                        
                        for year, yearpair in ys:
                            sy = self.get_siteyear(sid, year)

                            if year-1 in years:
                                prev = self.get_siteyear(sid, year-1)
                            else:
                                prev = None

                            if year+1 in years:
                                next = self.get_siteyear(sid, year+1)
                            else:
                                next = None

                            if species not in sy.species:
                                species_in_last = (prev is not None and species in prev.species)
                                species_in_next = (next is not None and species in next.species)

                                if species_in_last or species_in_next:
                                    for i in range(n_peaks):
                                        flat = {
                                            'Species': species,
                                            'SiteID': sid,
                                            'Year': year,
                                            'YearPair': yearpair,
                                            'Gen': i
                                            }
                                        self.rows.append(flat)

                                pbar.update()
                                continue

                            sp = Species(species, sy)
                            peaks = Peaks(sp, n_peaks)
                            rows = peaks.generate_peaks(**kwargs)
                            for row in rows:
                                row['YearPair'] = yearpair
                            self.rows += rows

                            pbar.update()

            rows_df = pd.DataFrame(self.rows)

            # Keep only rows whose (Species, SiteID, YearPair) group has 2 distinct years.
            # This is to exclude the YearPairs where the species wasn't observed in either of the years.
            keep = rows_df.groupby(['Species', 'SiteID', 'YearPair'])['Year'].transform('nunique') == 2
            rows_df = rows_df[keep]

            self.peaks_df = rows_df.set_index(['Species', 'SiteID', 'Year']).sort_index()
            self.peaks_df = self.peaks_df.join(self.n_peaks, on='Species')

            self.peaks_df.to_csv(self.DATA_PATH + 'peaks_raw_winters.csv', index=True)

            print(f'Data saved to {self.DATA_PATH}peaks_raw_winters.csv')

        return self.peaks_df

class SiteYear:
    '''
    Child class for siteyear-level preparation and calculation.

    Attributes
    ----------
    siteid : int
        The site id that identifies the records to the specific site in the dataset.
    year : int
        The year of observations.
    dataset : Butterflies
        Parental object where the dataset is read and preprocessed.
    obs : pd.DataFrame
        Subset of the original data with only records on the given siteyear.
    species : set
        Set of all species observed on the given siteyear.

    Notes
    -----
    The class works as a child class for class Butterflies and as a parent class for class Species.

    See Also
    --------
    Butterflies : Parent class for dataset-level workflow.
    Species : Child class for species-level workflow.
    '''
    def __init__(self, siteid: int, year: int, dataset: Butterflies):
        self.siteid = siteid
        self.year = year
        self.dataset = dataset
        self.sitename = dataset.sitenames[siteid]
        
        mask = (dataset.df['SiteID_0'] == siteid) & (dataset.df['Year'] == year)
        if not mask.any():
            raise Exception(f'No observations for the given (SiteID, Year) -pair: ({self.siteid}, {self.year})')
        
        self.obs = dataset.df.loc[mask]
        
        self.species = set(self.obs['Species'].drop_duplicates())
    
    def __repr__(self):
        return f'SiteYear({self.siteid}, {self.year})'
    
    def __str__(self):
        return f'SiteYear({self.siteid}, {self.year})'
        
    @cached_property
    def daily(self):
        '''
        The daily observations of each species observed in the siteyear.
        '''
        daily = (
            self.obs.groupby(['Date', 'Species'],
                             as_index=True,
                             observed=False)
            ['Abundance'].sum()
            .unstack('Species', fill_value=0)
        )
        daily.index = daily.index.dayofyear

        return daily

    def plot(self, ax: plt.Axes=None, xlims: tuple=None, annot: bool=False, color: str='tab:blue'):
        if ax is None:
            _, ax = plt.subplots(figsize=(9, 2.5), layout='constrained')

        days = self.daily.index.to_numpy()
        levels = np.tile([1, -1], len(days) // 2 + 1)[:len(days)]

        ax.vlines(days, 0, levels, color=color)
        ax.axhline(0, color='black', linewidth=0.8)
        ax.plot(days, np.zeros_like(days), marker='o', linestyle='none',
                markerfacecolor='white', markeredgecolor=color)

        if annot:
            for day, level in zip(days, levels):
                ax.annotate(str(day), xy=(day, level), xytext=(0, 3 * np.sign(level)),
                            textcoords='offset points', ha='center',
                            va='bottom' if level > 0 else 'top', fontsize=8)

        if xlims is None:
            pad = 5
            ax.set_xlim(days.min() - pad, days.max() + pad)
        else:
            ax.set_xlim(*xlims)

        ax.set_ylim(-1.6, 1.6)
        ax.set_xlabel('doy')
        ax.yaxis.set_visible(False)
        ax.spines[['left', 'top', 'right']].set_visible(False)
        ax.set_title(f'{self.sitename} ({self.siteid}), {self.year} — {len(days)} visits')

        self.ax = ax
        return ax

class Species:
    '''
    Child class for species-level preparation, calculation and plotting.

    Parameters
    ----------
    relative : bool, optional
        Whether the abundances should be relative. Default is False.

    Attributes
    ----------
    species : str
        Name of the species.
    sy : SiteYear
        Parental object to define the siteyear-level of the workflow.
    
    Methods
    -------
    plot(ax=None, xlims=None, ylims=None, annot=False)
        Plot the time series abundance x doy of the species.
    
    Notes
    -----
    The class works as a child class for class SiteYear and as a parent class for class Peaks.

    See Also
    --------
    SiteYear : Parent class for siteyear-level workflow.
    Peaks : Child class for peaks-level workflow.
    '''
    def __init__(self, species: str, sy: SiteYear, *, relative: bool=False):
        self.sy = sy
        self.species = species
        self._total = self.sy.daily[self.species].to_numpy(dtype='int').sum() if relative else 1
        
        if self.species not in self.sy.species:
            raise Exception(f'No observations of the given species: ({self.species})')
        
        self.fig, self.ax = None, None
    
    @cached_property
    def y(self):
        '''
        Daily abundance of the species in the siteyear as a numpy.ndarray.
        '''
        return self.sy.daily[self.species].to_numpy(dtype='int') / self._total

    @cached_property
    def t(self):
        '''
        Observation days of the given siteyear.
        '''
        return self.sy.daily[self.species].index.to_numpy(dtype='int')
    @cached_property
    def ys(self):
        '''
        Daily abundance of the species in the siteyear as a pandas.Series.
        '''
        return self.sy.daily[self.species] / self._total
    
    def plot(self,
             *,
             ax=None,
             xlims=None,
             ylims=None,
             annot=False):
        
        if ax is None:
            legend = True
            self.fig, self.ax = plt.subplots()
        else:
            legend = False
            self.ax = ax
        
        self.ax.plot(self.t, self.y, alpha=0.8)

        self.ax.scatter(self.t, self.y, marker='.', label='Daily abundance')
        if xlims is None:
            xlims = (min(100, self.t.min()-5), max(300, self.t.max()+5))
        self.ax.set_xlim(xlims)
        if ylims is None:
            ylims = (0, max(20 / self._total, self.y.max()))
        self.ax.set_ylim(ylims)

        if annot:
            for i, (ti, yi) in enumerate(zip(self.t, self.y)):
                self.ax.annotate(self.t[i], (ti, yi),
                                ha = 'center',
                                va = 'bottom',
                                size='x-small',
                                rotation=45)
        self.ax.set_title(self.sy.year)
        self.ax.grid(True, alpha=0.3)
        
        if legend:
            self.ax.legend()
            self.ax.set_xlabel('doy')
            self.ax.set_ylabel('daily abundance')

class Peaks:
    '''
    Child class for peak level calculation and plotting.

    Parameters
    ----------
    species : Species
        Parental object to define the species-level of the workflow.
    n_peaks : int
        Maximum number of peaks expected to be found. (~voltinism)

    Attributes
    ----------
    sp : Species
        Parental object to define the species-level of the workflow.
    species : str
        The name of the species.
    n_peaks : int
        Maximum number of peaks expected to be found. (~voltinism)
    fig : matplotlib.figure.Figure
        Figure where the peaks should be plotted.
    ax : matplotlib.axes.Axes
        Axes where the peaks should be plotted.
    
    Notes
    -----
    The class works as a child class for class Species.

    See Also
    --------
    Species : Parent class for siteyear-level workflow.
    '''
    def __init__(self, species: Species, n_peaks: int):
        self.sp = species
        self.species = self.sp.species

        self.n_peaks = n_peaks
        
        self.fig, self.ax = self.sp.fig, self.sp.ax

        self.peaks = None
    
    @cached_property
    def y(self):
        return self.sp.y
    @cached_property
    def t(self):
        return self.sp.t
    @cached_property
    def ys(self):
        return self.sp.ys

    def __temporal_gaussian_filter(self, y: np.ndarray, t: np.ndarray, sigma: float):
        if sigma <= 0:
            raise ValueError(
                f"Invalid value for sigma: {sigma}. "
                "Value must be strictly positive"
            )

        t = np.asarray(t)
        y = np.asarray(y)

        dt = t[:, None] - t[None, :]
        weights = np.exp(-0.5 * (dt / sigma) ** 2)

        return (weights @ y) / weights.sum(axis=1)
    
    def detect_peaks(self, *,
                     sigma: float | None = None,
                     distance: int=3,
                     height: int=0):
        '''
        The algorithm for peak detection on the species' daily abundance time series data.

        Parameters
        ----------
        sigma : float, optional
            The sigma parameter of the gaussian kernel used in smoothing.
        distance : int, optional
            The minimum (inclusive) required distance between two peaks measured in sample points. Default is 3. See scipy.signal.find_peaks
        height : float, optional
            The minimum (inclusive) required height for a peak. Default is 0.
        
        Notes
        -----
        The method identifies the self.n_peaks most prominent peaks that satisfy the distance and height requirements.
        This is done for both the original signal and the smoothed signal, and the results are saved as attributes
        self.result and self.result_flt respectively, where 'result' indicates peak var, height etc.
        
        See Also
        --------
        scipy.ndimage.gaussian_filter1d
            Gaussian smoothing filter
        scipy.signal.find_peaks
            Prominence-based peak detection
        '''

        candidates = []

        # Add a small jitter to increase stability against ties
        eps = 1e-12
        self.y_pad = np.pad(self.y + eps*self.t*(self.y>0), 1) # zero-padding + jitter
        self.t_pad = np.pad(self.t, 1, constant_values=(self.t[0]-1, self.t[-1]+1)) # doy-padding

        peaks, peak_props = find_peaks(self.y_pad, height=height, distance=distance, prominence=(None, None))
        peak_idx = np.argsort(peak_props['prominences'])[-self.n_peaks:]

        peak_props = {key: props[peak_idx] for key, props in peak_props.items()}

        self.left_bases, self.right_bases = peak_props['left_bases'], peak_props['right_bases']

        peaks = peaks[peak_idx]
        self.peaks = self.t_pad[peaks]
        self.heights = peak_props['peak_heights']

        candidates.append(peaks)

        ########################
        sigma = 7 if sigma is None else sigma
        self.y_flt = self.__temporal_gaussian_filter(self.y, self.t, sigma)
        self.y_flt = np.pad(self.y_flt, 1) # zero-padding but no jitter

        peaks_flt, peak_props_flt = find_peaks(self.y_flt, height=height, distance=distance, prominence=(None, None))

        peak_idx = np.argsort(peak_props_flt['prominences'])[-self.n_peaks:]

        peak_props_flt = {key: props[peak_idx] for key, props in peak_props_flt.items()}

        self.left_bases_flt, self.right_bases_flt = peak_props_flt['left_bases'], peak_props_flt['right_bases']

        peaks_flt = peaks_flt[peak_idx]
        self.peaks_flt = self.t_pad[peaks_flt]
        self.heights_flt = peak_props_flt['peak_heights']

        candidates.append(peaks_flt)
        
        self.differ = all(np.isin(candidates[0], candidates[1])) and len(candidates[0]) == len(candidates[1])
    
    def plot_peaks(self, which: Literal['O', 'S']='S'):
        '''
        Function for plotting the detected peaks using self.detect_peaks.

        Parameters
        ----------
        which : {'O', 'S'}, default='S'
            Should the peaks calculated from the original signal ('O') or the gaussian-smoothed signal ('S') be plotted.
        '''
        if self.ax is None:
            legend = True
            self.sp.plot()
            self.fig, self.ax = self.sp.fig, self.sp.ax
        else:
            legend = False
        
        if self.peaks is None:
            raise Exception(f'No peaks detected. Please run Peaks.detect_peaks(args) first.')
        
        if which == 'O':
            peaks = self.peaks
            heights = self.heights
            left_bases = self.left_bases
            right_bases = self.right_bases
            y = self.y_pad

        elif which == 'S':
            peaks = self.peaks_flt
            heights = self.heights_flt
            left_bases = self.left_bases_flt
            right_bases = self.right_bases_flt
            y = self.y_flt
        else:
            raise ValueError

        self.ax.vlines(self.peaks, 0, self.heights,
                       linestyle='--',
                       alpha=0.8,
                       color='tab:blue',
                       label='Peak (original)')

        if which == 'S':
            self.ax.plot(self.t_pad,
                         y,
                         alpha=0.8,
                         color='tab:red',
                         label='Smoothed signal')
            self.ax.vlines(peaks,
                           0,
                           heights,
                           linestyle='--',
                           alpha=0.8,
                           color='tab:red',
                           label='Peak (smoothed)')

        for i, (ti, yi) in enumerate(zip(peaks, self.ys.loc[peaks])):
            self.ax.annotate(peaks[i], (ti, yi),
                            ha = 'center',
                            va = 'bottom',
                            size='x-small',
                            rotation=45)
        
        order = np.argsort(heights) # plot from lowest to highest
        filled = np.zeros_like(y, dtype=bool)
        color_order = np.argsort(np.argsort(peaks)) # choose color by peak rank
        colors = ['tab:orange', 'tab:green', 'tab:red']

        for (l, r), co in zip(zip(left_bases[order], right_bases[order]), color_order[order]):
            mask = (
                (self.t_pad >= self.t_pad[l]) &
                (self.t_pad <= self.t_pad[r])
                )

            filled_mask = filled.copy()

            if filled_mask.any():
                filled_mask[:-1] &= filled[1:]
                filled_mask[1:] &= filled[:-1]

            mask &= ~filled_mask
            self.ax.fill_between(self.t_pad,
                                 0,
                                 y,
                                 where=mask,
                                 zorder=0,
                                 alpha=0.3,
                                 color=colors[co],
                                 label=f'Gen {co}')

            filled |= mask

        if legend:
            self.ax.legend()

    def generate_peaks(self, **kwargs):
        self.detect_peaks(**kwargs)
        self.t_pad = np.pad(self.t, 1, constant_values=(self.t[0]-1, self.t[-1]+1))
        
        peaks = self.peaks
        heights = self.heights
        left_bases = self.left_bases
        right_bases = self.right_bases

        order = np.argsort(heights) # sort from lowest to highest
        filled = np.zeros_like(self.y_pad, dtype=bool)
        gen = np.argsort(np.argsort(peaks)) # generation

        rows = []

        for (l, r), g, pos, h in zip(zip(left_bases[order], right_bases[order]), gen[order], peaks[order], heights[order]):
            mask = (
                (self.t_pad >= self.t_pad[l]) &
                (self.t_pad <= self.t_pad[r])
                )

            filled_mask = filled.copy()

            if filled_mask.any():
                filled_mask[:-1] &= filled[1:]
                filled_mask[1:] &= filled[:-1]

            mask &= ~filled_mask

            idx = np.flatnonzero(mask)

            # Left and right endpoints of a peak, with padding correction
            left = idx[0] if idx[0] > 0 else 1

            right = idx[-1] if idx[-1] < len(self.t_pad)-1 else -2

            # Number of observational days within this peak, with padding correction
            width = len(idx) if idx[0] != 0 and idx[-1] != len(self.t_pad)-1 else len(idx)-1

            rows.append({
                'Species': self.species,
                'SiteID': self.sp.sy.siteid,
                'Year': self.sp.sy.year,
                'Gen': g,
                'Position': pos,
                'Left': self.t_pad[left],
                'Right': self.t_pad[right],
                'Height': round(h),
                'Abundance': self.ys[pos].round(),
                'Left_height': round(self.y_pad[left]),
                'Right_height': round(self.y_pad[right]),
                'Left_abundance': round(self.y_pad[left]),
                'Right_abundance': round(self.y_pad[right]),
                'Integral': round(self.y_pad[mask].sum()),
                'Total_abundance': round(self.y_pad[mask].sum()),
                'Width': width,
                'Filtered': False
            })

            filled |= mask

        peaks_flt = self.peaks_flt
        heights_flt = self.heights_flt
        left_bases_flt = self.left_bases_flt
        right_bases_flt = self.right_bases_flt

        order = np.argsort(heights_flt) # sort from lowest to highest
        filled = np.zeros_like(self.y_flt, dtype=bool)
        gen = np.argsort(np.argsort(peaks_flt)) # generation

        for (l, r), g, pos, h in zip(zip(left_bases_flt[order], right_bases_flt[order]), gen[order], peaks_flt[order], heights_flt[order]):
            # Fill with water
            mask = (
                (self.t_pad >= self.t_pad[l]) &
                (self.t_pad <= self.t_pad[r])
                )

            filled_mask = filled.copy()

            # The boundary is shared by two peaks, so extend the True region by one to both directions
            if filled_mask.any():
                filled_mask[:-1] &= filled[1:]
                filled_mask[1:] &= filled[:-1]

            mask &= ~filled_mask

            idx = np.flatnonzero(mask)

            # Left and right endpoints of a peak, with padding correction
            left = idx[0] if idx[0] > 0 else 1

            right = idx[-1] if idx[-1] < len(self.t_pad)-1 else -2

            # Number of observational days within this peak, with padding correction
            width = len(idx) if idx[0] != 0 and idx[-1] != len(self.t_pad)-1 else len(idx)-1

            rows.append({
                'Species': self.species,
                'SiteID': self.sp.sy.siteid,
                'Year': self.sp.sy.year,
                'Gen': g,
                'Position': pos,
                'Left': self.t_pad[left],
                'Right': self.t_pad[right],
                'Height': h,
                'Abundance': self.ys[pos].round(),
                'Left_height': self.y_flt[left],
                'Right_height': self.y_flt[right],
                'Left_abundance': round(self.y_pad[left]),
                'Right_abundance': round(self.y_pad[right]),
                'Integral': self.y_flt[mask].sum(),
                'Total_abundance': round(self.y_pad[mask].sum()),
                'Width': width,
                'Filtered': True
            })

            filled |= mask


        self.peaks_chunk = (
            pd.DataFrame(rows)
            .set_index(['Species', 'SiteID', 'Year'])
            .sort_index()
        )

        return rows

class PeaksPostProcessing:
    def __init__(self, dataset: Butterflies, winters=False):
        self.butterflies = dataset
        if hasattr(dataset, 'peaks_df'):
            self.peaks_df = dataset.peaks_df.copy()
        else:
            raise(AttributeError(f"{type(dataset).__name__} has no attribute 'peaks_df'. Please run {type(dataset).__name__}.generate_peaks() first."))

        if winters:
            self.filename = 'peaks_winter_postprocessed'
        else:
            self.filename = 'peaks_summer_postprocessed'

        self.winters = winters

        peak_counts = (
            dataset.peaks_df.reset_index()
            .groupby(['Species', 'SiteID', 'Year', 'Filtered'])['Gen']
            .agg(n_detected='nunique')
        )

        self.peaks_df = self.peaks_df.set_index('Filtered', append=True)
        self.peaks_df = self.peaks_df.join(peak_counts, on=['Species', 'SiteID', 'Year', 'Filtered'])
        self.peaks_df['n_missing'] = self.peaks_df['Vol_maxFIN'] - self.peaks_df['n_detected']
        self.peaks_df = self.peaks_df.reset_index('Filtered')

        max_detected = (
            self.peaks_df
            .groupby(['Species', 'SiteID', 'Year'])['n_detected']
            .agg(max_detected='max')
        )

        self.peaks_df = self.peaks_df.join(max_detected, on=['Species', 'SiteID', 'Year'])

    def combine(self, df: pd.DataFrame, favor: Literal['O', 'S']='S'):
        if self.winters:
            df = df.set_index('YearPair', append=True)
            df = df.swaplevel()
        df = df.set_index('Gen', append=True)
        df = df.sort_values('Filtered', ascending=False)

        if favor == 'O':
            df = df.loc[~df.index.duplicated(keep='last')]
        elif favor == 'S':
            df = df.loc[~df.index.duplicated(keep='first')]

        df = df.reset_index('Gen')
        if self.winters:
            df = df.reset_index('YearPair')
        df = df.sort_index()

        return df


    def calculate_stats(self, combine: bool=True, favor: Literal['O', 'S']='S'):
        allpeaks = self.peaks_df.query('n_missing == 0')

        if combine:
            allpeaks = self.combine(allpeaks)
        else:
            allpeaks = allpeaks.set_index('Gen', append=True)

        allpeaks = allpeaks.sort_index()

        stats = allpeaks.groupby(['Species', 'Gen']).agg(
            median_Position = ('Position', 'median'),
            median_Left = ('Left', 'median'),
            median_Right = ('Right', 'median'),
            q1_Position = ('Position', lambda x: x.quantile(0.25)),
            q3_Position = ('Position', lambda x: x.quantile(0.75)),
            d1_Position = ('Position', lambda x: x.quantile(0.1)),
            d9_Position = ('Position', lambda x: x.quantile(0.9)),
            q1_Left = ('Left', lambda x: x.quantile(0.25)),
            q3_Left = ('Left', lambda x: x.quantile(0.75)),
            d1_Left = ('Left', lambda x: x.quantile(0.1)),
            d9_Left = ('Left', lambda x: x.quantile(0.9)),
            q1_Right = ('Right', lambda x: x.quantile(0.25)),
            q3_Right = ('Right', lambda x: x.quantile(0.75)),
            d1_Right = ('Right', lambda x: x.quantile(0.1)),
            d9_Right = ('Right', lambda x: x.quantile(0.9)),
        ) if combine else allpeaks.groupby(['Species', 'Filtered', 'Gen']).agg(
            median_Position = ('Position', 'median'),
            median_Left = ('Left', 'median'),
            median_Right = ('Right', 'median'),
            q1_Position = ('Position', lambda x: x.quantile(0.25)),
            q3_Position = ('Position', lambda x: x.quantile(0.75)),
            d1_Position = ('Position', lambda x: x.quantile(0.1)),
            d9_Position = ('Position', lambda x: x.quantile(0.9)),
            q1_Left = ('Left', lambda x: x.quantile(0.25)),
            q3_Left = ('Left', lambda x: x.quantile(0.75)),
            d1_Left = ('Left', lambda x: x.quantile(0.1)),
            d9_Left = ('Left', lambda x: x.quantile(0.9)),
            q1_Right = ('Right', lambda x: x.quantile(0.25)),
            q3_Right = ('Right', lambda x: x.quantile(0.75)),
            d1_Right = ('Right', lambda x: x.quantile(0.1)),
            d9_Right = ('Right', lambda x: x.quantile(0.9)),
        )
        return stats

    def plot_peaks_distribution(self,
                                species: str,
                                *,
                                kind: Literal['histogram', 'peaks']='peaks',
                                var: str='Position',
                                quantiles: Literal['IQR', 'IDR']='IQR'):

        if isinstance(species, str):
            species = [species]

        stats = self.calculate_stats(combine=False)

        for sp in species:
            n_peaks = int(self.butterflies.n_peaks.loc[sp])

            fig, axes = plt.subplots(2, n_peaks, figsize=(n_peaks*6.4, 2*4.8), squeeze=False, constrained_layout=True)

            axes = axes.flatten()

            fig.suptitle(
                f'{sp}: Estimated peak positions',
                va='bottom',
                fontsize=16
                )

            colors = ['tab:orange', 'tab:green', 'tab:red']

            for j in range(len(axes) // 2):
                peaks_df_j = self.peaks_df.query(f'n_detected == {j+1}')

                peaks_df_j = peaks_df_j.set_index('Gen', append=True)
        
                peaks_df_o_j = peaks_df_j.query('Filtered == False')

                peaks_df_flt_j = peaks_df_j.query('Filtered == True')

                nopeaks_o = sp not in peaks_df_o_j.index.get_level_values('Species').unique()
                nopeaks_flt = sp not in peaks_df_flt_j.index.get_level_values('Species').unique()
                if nopeaks_o:
                    axes[j].grid(alpha=0.3)
                    axes[j].set_xlim(0, 365)
                    axes[j].set_title(f'{j+1} peaks detected')

                    axes[j].text(
                        0.5, 0.5,
                        '<N/A>',
                        transform=axes[j].transAxes,
                        ha='center',
                        va='center'
                    )
                else:
                    peaks_df_o_j = peaks_df_o_j.loc[sp]

                if nopeaks_flt:
                    axes[j+n_peaks].grid(alpha=0.3)
                    axes[j+n_peaks].set_xlim(0, 365)
                    axes[j+n_peaks].set_title(f'{j+1} peaks detected')

                    axes[j+n_peaks].text(
                        0.5, 0.5,
                        '<N/A>',
                        transform=axes[j+n_peaks].transAxes,
                        ha='center',
                        va='center'
                    )
                else:
                    peaks_df_flt_j = peaks_df_flt_j.loc[sp]

                if kind == 'histogram':
                    for i in range(j+1):
                        peaks_df_o_ij = peaks_df_o_j.xs(i, level='Gen')
                        peaks_df_flt_ij = peaks_df_flt_j.xs(i, level='Gen')

                        if not nopeaks_o:
                            axes[j].hist(peaks_df_o_ij[var], label=f'Gen {i}', color=colors[i], alpha=0.5)
                        if not nopeaks_flt:
                            axes[j+n_peaks].hist(peaks_df_flt_ij[var], label=f'Gen {i}', color=colors[i], alpha=0.5)

                    axes[j].grid(alpha=0.3)
                    axes[j].set_xlim(0, 365)

                    axes[j+n_peaks].grid(alpha=0.3)
                    axes[j+n_peaks].set_xlim(0, 365)

                elif kind == 'peaks':
                    for i in range(j+1):
                        peaks_df_o_ij = peaks_df_o_j.xs(i, level='Gen')
                        peaks_df_flt_ij = peaks_df_flt_j.xs(i, level='Gen')

                        height = f'Height' if var == 'Position' else f'{var}_height'

                        if not nopeaks_o:
                            axes[j].vlines(peaks_df_o_ij[var], 0, peaks_df_o_ij[height], label=f'Gen {i}', color=colors[i], alpha=0.8, zorder=2+j-i)
                        if not nopeaks_flt:
                            axes[j+n_peaks].vlines(peaks_df_flt_ij[var], 0, peaks_df_flt_ij[height], label=f'Gen {i}', color=colors[i], alpha=0.8, zorder=2+j-i)

                    axes[j].grid(alpha=0.3)
                    axes[j].set_xlim(0, 365)
                    axes[j].set_title(f'{j+1} peaks detected')

                    axes[j+n_peaks].grid(alpha=0.3)
                    axes[j+n_peaks].set_xlim(0, 365)
                    axes[j+n_peaks].set_title(f'{j+1} peaks detected (filtered)')

                for i in range(n_peaks):
                    if (sp, False, i) not in stats.index:
                        continue
                    if (sp, True, i) not in stats.index:
                        continue
                    
                    axes[j].vlines(stats.loc[sp, False, i][f'median_{var}'], 0, 1, transform=axes[j].get_xaxis_transform(), linestyle=':', alpha=0.3, label=f'median ({var})', color='black', zorder=1)
                    axes[j+n_peaks].vlines(stats.loc[sp, True, i][f'median_{var}'], 0, 1, transform=axes[j+n_peaks].get_xaxis_transform(), linestyle=':', alpha=0.3, label=f'median ({var})', color='black', zorder=1)

                    if quantiles == 'IQR':                
                        axes[j].fill_between(stats.loc[sp, False, i][[f'q1_{var}', f'q3_{var}']], 0, 1, transform=axes[j].get_xaxis_transform(), alpha=0.2, label=f'IQR ({var})', color='black', edgecolor=None)

                        axes[j+n_peaks].fill_between(stats.loc[sp, True, i][[f'q1_{var}', f'q3_{var}']], 0, 1, transform=axes[j+n_peaks].get_xaxis_transform(), alpha=0.2, label=f'IQR ({var})', color='black', edgecolor=None)

                    elif quantiles == 'IDR':
                        axes[j].fill_between(stats.loc[sp, False, i][[f'q1_{var}', f'q3_{var}']], 0, 1, transform=axes[j].get_xaxis_transform(), alpha=0.2, label=f'IQR ({var})', color='black', edgecolor=None)
                        axes[j].fill_between(stats.loc[sp, False, i][[f'd1_{var}', f'q1_{var}']], 0, 1, transform=axes[j].get_xaxis_transform(), alpha=0.1, label=f'IDR ({var})', color='black', edgecolor=None)
                        axes[j].fill_between(stats.loc[sp, False, i][[f'q3_{var}', f'd9_{var}']], 0, 1, transform=axes[j].get_xaxis_transform(), alpha=0.1, label=f'IDR ({var})', color='black', edgecolor=None)

                        axes[j+n_peaks].fill_between(stats.loc[sp, True, i][[f'q1_{var}', f'q3_{var}']], 0, 1, transform=axes[j+n_peaks].get_xaxis_transform(), alpha=0.2, label=f'IQR ({var})', color='black', edgecolor=None)
                        axes[j+n_peaks].fill_between(stats.loc[sp, True, i][[f'd1_{var}', f'q1_{var}']], 0, 1, transform=axes[j+n_peaks].get_xaxis_transform(), alpha=0.1, label=f'IDR ({var})', color='black', edgecolor=None)
                        axes[j+n_peaks].fill_between(stats.loc[sp, True, i][[f'q3_{var}', f'd9_{var}']], 0, 1, transform=axes[j+n_peaks].get_xaxis_transform(), alpha=0.1, label=f'IDR ({var})', color='black', edgecolor=None)

                    elif quantiles == 'MFP':
                        axes[j].fill_between(stats.loc[sp, False, i][['median_Left', 'median_Right']], 0, 1, transform=axes[j].get_xaxis_transform(), alpha=0.2, label=f'MFP (Gen {i})', color=colors[i], edgecolor=None)
                        
                        axes[j+n_peaks].fill_between(stats.loc[sp, True, i][['median_Left', 'median_Right']], 0, 1, transform=axes[j+n_peaks].get_xaxis_transform(), alpha=0.2, label=f'MFP (Gen {i})', color=colors[i], edgecolor=None)


            handles, labels = max(
                (ax.get_legend_handles_labels() for ax in axes),
                key=lambda x: len(x[0])
            )
            by_label = dict(sorted(zip(labels, handles), key=lambda x: x[0]))

            fig.legend(
                handles=by_label.values(),
                labels=by_label.keys(),
                loc='center right',
                bbox_to_anchor=(1.02, 0.5)
                )

    def plot_combined_peaks_distribution(self,
                                         species: str,
                                         *,
                                         favor: Literal['O', 'S']='S',
                                         kind: Literal['histogram', 'peaks']='peaks',
                                         var: str='Position',
                                         quantiles: Literal['IQR', 'IDR']='IQR'):
        if isinstance(species, str):
            species = [species]

        stats = self.calculate_stats(combine=True, favor=favor)

        for sp in species:
            n_peaks = int(self.butterflies.n_peaks.loc[sp])

            fig, axes = plt.subplots(1, n_peaks, figsize=(n_peaks*6.4, 4.8), squeeze=False, constrained_layout=True)

            axes = axes.flatten()

            fig.suptitle(
                f'{sp}: Estimated peak positions',
                va='bottom',
                fontsize=16
                )

            colors = ['tab:orange', 'tab:green', 'tab:red']

            for j in range(len(axes)):
                peaks_df_j = self.peaks_df.query(f'n_detected == {j+1} & max_detected == {j+1}')

                peaks_df_j = self.combine(peaks_df_j, favor=favor)

                peaks_df_j = peaks_df_j.set_index('Gen', append=True)

                if sp not in peaks_df_j.index.get_level_values('Species').unique():
                    axes[j].grid(alpha=0.3)
                    axes[j].set_xlim(0, 365)
                    axes[j].set_title(f'{j+1} peaks detected')

                    axes[j].text(
                        0.5, 0.5,
                        '<N/A>',
                        transform=axes[j].transAxes,
                        ha='center',
                        va='center'
                    )
                    continue
                else:
                    peaks_df_j = peaks_df_j.loc[sp]

                if kind == 'histogram':
                    for i in range(j+1):
                        peaks_df_ij = peaks_df_j.xs(i, level='Gen')
                        bins = int(2*np.ceil(np.cbrt(len(peaks_df_ij))))
                        axes[j].hist(peaks_df_ij[var], bins=bins, range=(0, 365), label=f'Gen {i}', color=colors[i], alpha=0.5)

                    axes[j].grid(alpha=0.3)
                    axes[j].set_xlim(0, 365)
                    axes[j].set_title(f'{j+1} peaks detected')

                elif kind == 'peaks':
                    for i in range(j+1):
                        peaks_df_ij = peaks_df_j.xs(i, level='Gen')
                        pos = var
                        height = 'Height' if var == 'Position' else f'{var}_height'
                        axes[j].vlines(peaks_df_ij[pos], 0, peaks_df_ij[height], label=f'Gen {i}', color=colors[i], alpha=0.8, zorder=2+j-i)

                    axes[j].grid(alpha=0.3)
                    axes[j].set_xlim(0, 365)
                    axes[j].set_title(f'{j+1} peaks detected')

                for i in range(n_peaks):
                    if (sp, i) not in stats.index:
                        continue
                    axes[j].vlines(stats.loc[sp, i][f'median_{var}'], 0, 1, transform=axes[j].get_xaxis_transform(), linestyle=':', alpha=0.3, label=f'median ({var})', color='black', zorder=1)

                    if quantiles == 'IQR':                
                        axes[j].fill_between(stats.loc[sp, i][[f'q1_{var}', f'q3_{var}']], 0, 1, transform=axes[j].get_xaxis_transform(), alpha=0.2, label=f'IQR ({var})', color='black', edgecolor=None)

                    elif quantiles == 'IDR':
                        axes[j].fill_between(stats.loc[sp, i][[f'q1_{var}', f'q3_{var}']], 0, 1, transform=axes[j].get_xaxis_transform(), alpha=0.2, label=f'IQR ({var})', color='black', edgecolor=None)
                        axes[j].fill_between(stats.loc[sp, i][[f'd1_{var}', f'q1_{var}']], 0, 1, transform=axes[j].get_xaxis_transform(), alpha=0.1, label=f'IDR ({var})', color='black', edgecolor=None)
                        axes[j].fill_between(stats.loc[sp, i][[f'q3_{var}', f'd9_{var}']], 0, 1, transform=axes[j].get_xaxis_transform(), alpha=0.1, label=f'IDR ({var})', color='black', edgecolor=None)
                    elif quantiles == 'MFP':
                        axes[j].fill_between(stats.loc[sp, i][['median_Left', 'median_Right']], 0, 1, transform=axes[j].get_xaxis_transform(), alpha=0.2, label=f'MFP (Gen {i})', color=colors[i], edgecolor=None)

            handles, labels = max(
                (ax.get_legend_handles_labels() for ax in axes),
                key=lambda x: len(x[0])
            )
            
            by_label = dict(sorted(zip(labels, handles), key=lambda x: x[0]))

            fig.legend(
                handles=by_label.values(),
                labels=by_label.keys(),
                loc='center right',
                bbox_to_anchor=(1.02, 0.5)
                )

    def add_nullpeaks(self,
                      combine: bool=None,
                      favor: Literal['O', 'S']=None):
        if combine is None and favor is None:
            raise(ValueError('Must provide values for combine (bool) and favor (\'O\'/\'S\')'))
        elif favor != 'O' and favor != 'S':
            raise(ValueError(f'Invalid value for favor: {favor}. Accepted values are \'O\' (Original) and \'S\' (Smoothed).'))

        bivoltine = self.peaks_df.query('Vol_maxFIN == 2')
        trivoltine = self.peaks_df.query('Vol_maxFIN == 3')

        if not combine and favor == 'O':
            bivoltine = bivoltine.query('Filtered == False')
            trivoltine = trivoltine.query('Filtered == False')
        elif not combine and favor == 'S':
            bivoltine = bivoltine.query('Filtered == True')
            trivoltine = trivoltine.query('Filtered == True')

        stats = self.calculate_stats(False)

        allpeaks = self.peaks_df.query('n_missing == 0')

        if combine:
            allpeaks = self.combine(allpeaks, favor=favor)
        else:
            if favor == 'O':
                allpeaks = allpeaks.query('Filtered == False')
            elif favor == 'S':
                allpeaks = allpeaks.query('Filtered == True')

        if self.winters:
            allpeaks = allpeaks.set_index('YearPair', append=True)
            allpeaks = allpeaks.swaplevel()

        allpeaks = allpeaks.sort_index()

        nullpeaks = []

        # Null-peaks for bivoltine: If only 1 peak was detected, check which Gen it most likely
        # is (by IDR) and set the other to be a null peak. (Null peak insertion or/and Gen correction)

        # Get the (SiteID, Year, Filtered) -triplets for bivoltine species, when only 1 peak is detected (original or smoothed)
        
        oneshort = bivoltine.query('n_detected == 1')

        if combine:
            oneshort = oneshort.query('max_detected == 1')
            oneshort = self.combine(oneshort, favor=favor)
        else:
            if favor == 'O':
                oneshort = oneshort.query('Filtered == False')
            elif favor == 'S':
                oneshort = oneshort.query('Filtered == True')

        print('Generating null peaks for bivoltine species')
        with tqdm(total=len(oneshort), unit=' peaks') as pbar:
            for idx, peak in oneshort.iterrows():
                species, siteid, year = idx
                gen = peak['Gen']
                pbar.set_description(f'{species}')

                if (species, False, 0) not in stats.index:
                    print(f'\nToo few observations of species {species} generation 0, nullpeak addition fails.')
                    pbar.update()
                    continue
                if (species, False, 1) not in stats.index:
                    print(f'\nToo few observations of species {species} generation 1, nullpeak addition fails.')
                    pbar.update()
                    continue

                median_0 = stats.loc[species, False, 0]['median_Position']
                right_0 = stats.loc[species, False, 0]['median_Right']

                median_1 = stats.loc[species, False, 1]['median_Position']
                left_1 = stats.loc[species, False, 1]['median_Left']

                gen0 = (peak['Position'] <= right_0)
                gen1 = (peak['Position'] >= left_1)

                sy = self.butterflies.get_siteyear(siteid, year)
                days_visited = sy.daily.index.to_series()

                position_0 = abs(days_visited - median_0).idxmin()
                position_1 = abs(days_visited - median_1).idxmin()

                height_0 = sy.daily[species].loc[position_0]
                height_1 = sy.daily[species].loc[position_1]

                visited_0 = days_visited.le(right_0).sum() >= 2
                visited_1 = days_visited.ge(left_1).sum() >= 2

                if self.winters:
                    yearpair = peak['YearPair']
                    peak = peak.drop('YearPair')
                    index = pd.MultiIndex.from_tuples([(species, siteid, yearpair, year)],
                                                        names=['Species', 'SiteID', 'YearPair', 'Year'])
                else:
                    index = pd.MultiIndex.from_tuples([(species, siteid, year)],
                                                        names=['Species', 'SiteID', 'Year'])
                if gen0 and visited_1:
                    values = {'Gen': 1,
                              'Position': position_1,
                              'Height': height_1,
                              'Abundance': 0, 
                              'Total_abundance': 0,
                              'Vol_maxFIN': 2}
                    null = pd.DataFrame(index=index, data=values)

                    nonnull = peak.to_frame().T
                    nonnull.index = index

                    nullpeaks.append(null)
                    nullpeaks.append(nonnull)
                elif gen1 and visited_0:
                    values = {'Gen': 0,
                              'Position': position_0,
                              'Height': height_0,
                              'Abundance': 0, 
                              'Total_abundance': 0,
                              'Vol_maxFIN': 2}
                    null = pd.DataFrame(index=index, data=values)

                    peak['Gen'] += 1
                    nonnull = peak.to_frame().T
                    nonnull.index = index

                    nullpeaks.append(null)
                    nullpeaks.append(nonnull)
                else:
                    values = {'Gen': 1,
                              'Vol_maxFIN': 2}
                    null = pd.DataFrame(index=index, data=values)

                    nonnull = peak.to_frame().T
                    nonnull.index = index

                    nullpeaks.append(null)
                    nullpeaks.append(nonnull)

                pbar.update()

        # Null-peaks for trivoltine: If only 1 peak was detected, check which Gen it most likely
        # is (by IDR) and set the others to be a null peaks.
        # If only 2 peaks were detected, check which Gen they most likely are (by IDR) and set the
        # remaining one to be a null peak. (Null peak insertion or/and Gen correction)

        twoshort = trivoltine.query('n_detected == 1')
        
        if combine:
            twoshort = twoshort.query('max_detected == 1')
            twoshort = self.combine(twoshort, favor=favor)
        else:
            if favor == 'O':
                twoshort = twoshort.query('Filtered == False')
            elif favor == 'S':
                twoshort = twoshort.query('Filtered == True')

        print('Generating null peaks for trivoltine species')
        with tqdm(total=len(twoshort), unit=' peaks') as pbar:
            for idx, peak in twoshort.iterrows():
                species, siteid, year = idx
                pbar.set_description(f'{species}')

                median_0 = stats.loc[species, False, 0]['median_Position']
                right_0 = stats.loc[species, False, 0]['median_Right']

                median_1 = stats.loc[species, False, 1]['median_Position']
                left_1 = stats.loc[species, False, 1]['median_Left']
                right_1 = stats.loc[species, False, 1]['median_Right']

                median_2 = stats.loc[species, False, 2]['median_Position']
                left_2 = stats.loc[species, False, 2]['median_Left']

                gen0 = (peak['Position'] <= right_0)
                gen1 = (peak['Position'] >= left_1) & (peak['Position'] <= right_1)
                gen2 = (peak['Position'] >= left_2)

                sy = self.butterflies.get_siteyear(siteid, year)
                days_visited = sy.daily.index.to_series()

                position_0 = abs(days_visited - median_0).idxmin()
                position_1 = abs(days_visited - median_1).idxmin()
                position_2 = abs(days_visited - median_2).idxmin()

                height_0 = sy.daily[species].loc[position_0]
                height_1 = sy.daily[species].loc[position_1]
                height_2 = sy.daily[species].loc[position_2]

                visited_0 = days_visited.le(right_0).sum() >= 2
                visited_1 = days_visited.between(left_1, right_1).sum() >= 2
                visited_2 = days_visited.ge(left_2).sum() >= 2

                if self.winters:
                    yearpair = peak['YearPair']
                    peak = peak.drop('YearPair')
                    index = pd.MultiIndex.from_tuples([(species, siteid, yearpair, year)],
                                                        names=['Species', 'SiteID', 'YearPair', 'Year'])
                else:
                    index = pd.MultiIndex.from_tuples([(species, siteid, year)],
                                                        names=['Species', 'SiteID', 'Year'])

                if gen0 and visited_1 and visited_2:
                    values = {'Gen': 1,
                              'Position': position_1,
                              'Height': height_1,
                              'Abundance': 0, 
                              'Total_abundance': 0,
                              'Vol_maxFIN': 3}
                    null_1 = pd.DataFrame(index=index, data=values)

                    values = {'Gen': 2,
                              'Position': position_2,
                              'Height': height_2,
                              'Abundance': 0,
                              'Total_abundance': 0,
                              'Vol_maxFIN': 3}
                    null_2 = pd.DataFrame(index=index, data=values)

                    nonnull = peak.to_frame().T
                    nonnull.index = index

                    nullpeaks.append(null_1)
                    nullpeaks.append(null_2)
                    nullpeaks.append(nonnull)

                elif gen1 and visited_0 and visited_2:
                    values = {'Gen': 0,
                              'Position': position_0,
                              'Height': height_0,
                              'Abundance': 0, 
                              'Total_abundance': 0,
                              'Vol_maxFIN': 3}
                    null_0 = pd.DataFrame(index=index, data=values)

                    values = {'Gen': 2,
                              'Position': position_2,
                              'Height': height_2,
                              'Abundance': 0, 
                              'Total_abundance': 0,
                              'Vol_maxFIN': 3}
                    null_2 = pd.DataFrame(index=index, data=values)

                    peak['Gen'] += 1
                    nonnull = peak.to_frame().T
                    nonnull.index = index

                    nullpeaks.append(null_0)
                    nullpeaks.append(null_2)
                    nullpeaks.append(nonnull)

                elif gen2 and visited_0 and visited_1:
                    values = {'Gen': 0,
                              'Position': position_0,
                              'Height': height_0,
                              'Abundance': 0, 
                              'Total_abundance': 0,
                              'Vol_maxFIN': 3}
                    null_0 = pd.DataFrame(index=index, data=values)

                    values = {'Gen': 1,
                              'Position': position_1,
                              'Height': height_1,
                              'Abundance': 0, 
                              'Total_abundance': 0,
                              'Vol_maxFIN': 3}
                    null_1 = pd.DataFrame(index=index, data=values)

                    peak['Gen'] += 2
                    nonnull = peak.to_frame().T
                    nonnull.index = index

                    nullpeaks.append(null_0)
                    nullpeaks.append(null_1)
                    nullpeaks.append(nonnull)

                else:
                    values = {'Gen': 1,
                              'Vol_maxFIN': 3}
                    null_1 = pd.DataFrame(index=index, data=values)

                    values = {'Gen': 2,
                              'Vol_maxFIN': 3}
                    null_2 = pd.DataFrame(index=index, data=values)

                    nonnull = peak.to_frame().T
                    nonnull.index = index

                    nullpeaks.append(null_1)
                    nullpeaks.append(null_2)
                    nullpeaks.append(nonnull)

                pbar.update()

        oneshort_tri = trivoltine.query('n_detected == 2')
                
        if combine:
            oneshort_tri = oneshort_tri.query('max_detected == 2')
            oneshort_tri = self.combine(oneshort_tri, favor=favor)
        else:
            if favor == 'O':
                oneshort_tri = oneshort_tri.query('Filtered == False')
            elif favor == 'S':
                oneshort_tri = oneshort_tri.query('Filtered == True')

        grouped = oneshort_tri.groupby(level=['Species', 'SiteID', 'Year'])

        with tqdm(total=len(grouped), unit=' peaks') as pbar:
            for (species, siteid, year), group in grouped:
                pbar.set_description(f'{species}')
                peak_0 = group.loc[species, siteid, year].query('Gen == 0').iloc[0]
                peak_1 = group.loc[species, siteid, year].query('Gen == 1').iloc[0]

                median_0 = stats.loc[species, False, 0]['median_Position']
                right_0 = stats.loc[species, False, 0]['median_Right']

                median_1 = stats.loc[species, False, 1]['median_Position']
                left_1 = stats.loc[species, False, 1]['median_Left']
                right_1 = stats.loc[species, False, 1]['median_Right']

                median_2 = stats.loc[species, False, 2]['median_Position']
                left_2 = stats.loc[species, False, 2]['median_Left']

                gen0_0 = (peak_0['Position'] <= right_0)
                gen1_0 = (peak_0['Position'] >= left_1) & (peak_0['Position'] <= right_1)

                gen1_1 = (peak_1['Position'] >= left_1) & (peak_1['Position'] <= right_1)
                gen2_1 = (peak_1['Position'] >= left_2)

                sy = self.butterflies.get_siteyear(siteid, year)
                days_visited = sy.daily.index.to_series()

                position_0 = abs(days_visited - median_0).idxmin()
                position_1 = abs(days_visited - median_1).idxmin()
                position_2 = abs(days_visited - median_2).idxmin()

                height_0 = sy.daily[species].loc[position_0]
                height_1 = sy.daily[species].loc[position_1]
                height_2 = sy.daily[species].loc[position_2]

                visited_0 = days_visited.le(right_0).sum() >= 2
                visited_1 = days_visited.between(left_1, right_1).sum() >= 2
                visited_2 = days_visited.ge(left_2).sum() >= 2

                if self.winters:
                    yearpair = peak_0['YearPair']
                    peak_0 = peak_0.drop('YearPair')
                    peak_1 = peak_1.drop('YearPair')
                    index = pd.MultiIndex.from_tuples([(species, siteid, yearpair, year)],
                                                        names=['Species', 'SiteID', 'YearPair', 'Year'])
                else:
                    index = pd.MultiIndex.from_tuples([(species, siteid, year)],
                                                        names=['Species', 'SiteID', 'Year'])

                if gen0_0 and gen1_1 and visited_2: # ./.\./.\....
                    values = {'Gen': 2,
                              'Position': position_2,
                              'Height': height_2,
                              'Abundance': 0, 
                              'Total_abundance': 0,
                              'Vol_maxFIN': 3}
                    null_2 = pd.DataFrame(index=index, data=values)

                    nonnull_0 = peak_0.to_frame().T
                    nonnull_0.index = index

                    nonnull_1 = peak_1.to_frame().T
                    nonnull_1.index = index

                    nullpeaks.append(null_2)
                    nullpeaks.append(nonnull_0)
                    nullpeaks.append(nonnull_1)

                elif gen0_0 and gen2_1 and visited_1: # ./.\...../.\.
                    values = {'Gen': 1,
                              'Position': position_1,
                              'Height': height_1,
                              'Abundance': 0, 
                              'Total_abundance': 0,
                              'Vol_maxFIN': 3}
                    null_1 = pd.DataFrame(index=index, data=values)

                    nonnull_0 = peak_0.to_frame().T
                    nonnull_0.index = index

                    peak_1['Gen'] += 1
                    nonnull_2 = peak_1.to_frame().T
                    nonnull_2.index = index

                    nullpeaks.append(null_1)
                    nullpeaks.append(nonnull_0)
                    nullpeaks.append(nonnull_2)

                elif gen1_0 and gen2_1 and visited_0: # ..../.\./.\.
                    values = {'Gen': 0,
                              'Position': position_0,
                              'Height': height_0,
                              'Abundance': 0, 
                              'Total_abundance': 0,
                              'Vol_maxFIN': 3}
                    null_0 = pd.DataFrame(index=index, data=values)

                    peak_0['Gen'] += 1
                    nonnull_1 = peak_0.to_frame().T
                    nonnull_1.index = index

                    peak_1['Gen'] += 1
                    nonnull_2 = peak_1.to_frame().T
                    nonnull_2.index = index

                    nullpeaks.append(null_0)
                    nullpeaks.append(nonnull_1)
                    nullpeaks.append(nonnull_2)

                else:
                    values = {'Gen': 2,
                              'Vol_maxFIN': 3}
                    null_2 = pd.DataFrame(index=index, data=values)

                    nonnull_0 = peak_0.to_frame().T
                    nonnull_0.index = index

                    nonnull_1 = peak_1.to_frame().T
                    nonnull_1.index = index

                    nullpeaks.append(null_2)
                    nullpeaks.append(nonnull_0)
                    nullpeaks.append(nonnull_1)

                pbar.update()

        if self.winters:
            flats = self.peaks_df[self.peaks_df['Position'].isna()]

            print('Generating nullpeaks for flat siteyears')
            with tqdm(total=len(flats), unit=' peaks') as pbar:
                for idx, peak in flats.iterrows():
                    species, siteid, year = idx
                    gen = peak['Gen']
                    n_peaks = int(peak['Vol_maxFIN'])

                    pbar.set_description(f'{species}')

                    for i in range(n_peaks):
                        if (species, False, i) not in stats.index:
                            print(f'\nToo few observations of species {species} generation 0, nullpeak addition fails.')
                            pbar.update()
                            continue

                    medians = stats.loc[species, False]['median_Position']
                    lefts = stats.loc[species, False]['median_Left']
                    rights = stats.loc[species, False]['median_Right']

                    sy = self.butterflies.get_siteyear(siteid, year)
                    days_visited = sy.daily.index.to_series()
                        
                    position = abs(days_visited - medians[gen]).idxmin()

                    if gen == 0 and n_peaks == 1:
                        visited = days_visited.between(lefts[gen], rights[gen]).sum() >= 2
                    elif gen == 0 and n_peaks >= 2:
                        visited = days_visited.le(rights[gen]).sum() >= 2
                    elif gen == 1 and n_peaks == 2:
                        visited = days_visited.ge(lefts[gen]).sum() >= 2
                    elif gen == 1 and n_peaks == 3:
                        visited = days_visited.between(lefts[gen], rights[gen]).sum() >= 2
                    elif gen == 2:
                        visited = days_visited.ge(lefts[gen]).sum() >= 2

                    yearpair = peak['YearPair']
                    peak = peak.drop('YearPair')
                    index = pd.MultiIndex.from_tuples([(species, siteid, yearpair, year)],
                                                        names=['Species', 'SiteID', 'YearPair', 'Year'])
                    if visited:
                        values = {'Gen': gen,
                                  'Position': position,
                                  'Height': 0,
                                  'Abundance': 0, 
                                  'Total_abundance': 0,
                                  'Vol_maxFIN': n_peaks}
                        null = pd.DataFrame(index=index, data=values)
    
                        nullpeaks.append(null)
                    else:
                        values = {'Gen': gen,
                                  'Vol_maxFIN': n_peaks}
                        null = pd.DataFrame(index=index, data=values)
    
                        nullpeaks.append(null)
    
                    pbar.update()

        done = threading.Event()

        def print_status():
            time.sleep(0.1)
            for dots in itertools.cycle(['.', '..', '...']):
                if done.is_set():
                    break
                sys.stdout.write(f'\rConcatenating{dots:<3}')
                sys.stdout.flush()
                time.sleep(0.5)

        thread = threading.Thread(target=print_status)
        thread.start()

        try:
            nullpeaks = pd.concat(nullpeaks)
            nullpeaks.index = pd.MultiIndex.from_tuples(list(nullpeaks.index))
            nullpeaks.index.names = ['Species', 'SiteID', 'YearPair', 'Year'] if self.winters else ['Species', 'SiteID', 'Year']
            self.allpeaks = pd.concat([
                allpeaks,
                nullpeaks
                ]).sort_index()
        finally:
            done.set()
            thread.join()

        sys.stdout.write('\rConcatenating... done!\n')
        sys.stdout.flush()

        if combine:
            suffix = '_combined_f' + favor
        else:
            suffix = '_' + favor

        self.allpeaks.to_csv(self.butterflies.DATA_PATH + self.filename + suffix + '.csv', index=True)
        print(f'Data saved to {self.butterflies.DATA_PATH + self.filename + suffix}.csv')
