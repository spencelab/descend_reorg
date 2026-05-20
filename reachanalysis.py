#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
@author: aspence
2026-05-20

Script and code used to analyze data and perform statistics for Smit et al paper,
Multimodal Descending Reorganization: Chemogenetic Excitation and Play Promote
Functional Recovery in Juvenile Spinal Cord Injury.

The data that this code takes as input to process and the outputs of it
are archived at:

The early portions of this code were hand written. Later portions with
assistance of ChatGPT, line 372 onward.

Andrew J Spence

Spence Laboratory, Temple University, Philadelphia USA
aspence@temple.edu
"""

# imports
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
# from scipy.signal import butter,filtfilt
from scipy.interpolate import UnivariateSpline
import seaborn as sns
idx = pd.IndexSlice
plt.rc('legend',fontsize=8)
#plt.rcParams["figure.figsize"] = (6.4,4.8)


## Early Development, Analyses, and Diagnostic Plots: ==============================================================
# This code not meant to be run to reproduce final analyses, it was used in development, kept for back-tracing.

if 0:
  def butter_lowpass_filter(data, cutoff, fs=250, order=5):
      nyq = 0.5 * fs
      normal_cutoff = cutoff / nyq
      # Get the filter coefficients 
      b, a = butter(order, normal_cutoff, btype='low', analog=False)
      y = filtfilt(b, a, data)
      return y

# frame per second for conversion to time
fps=250
pixpermm=38/6.35 # the plexiglass is 1/4 inch thick which is 6.35 mm. So this must be 38 pixels wide as clicked.
# The value above is now not used for final analysis, it's overridden by value in csv to use per video calibration.

def fixtheindex(df):
  if isinstance(df.index[0],str):
    print("Fixing index.")
    df.index = range(0,len(df))
  return(df)

# %% load file and metadata database
md=pd.read_csv('reachfiles.csv')
# %% okay laod them on to same time
dfs=[]
for ind in range(len(md)):
  df=pd.read_csv(md.loc[ind,'file'],index_col=0,header=[0,1,2])
  df=fixtheindex(df)
  df.loc[:,idx[:,:,['x','y']]]=df.loc[:,idx[:,:,['x','y']]].rolling(6,center=True).mean()
  dfs.append(df)
fn='Rupert_week2_cam2_Inhibitory Rat 5_2021-08-10_11_28_34_fr_wbgam_h264_nearlossless_safeDLC_resnet50_Rupert Reaching Videos_sampleOct3shuffle1_200000.csv'

# %% function that loads and plots one file
def plotreachkinfile(fn,xwall,ywall):
  df=pd.read_csv(fn,index_col=0,header=[0,1,2])
  # some files have file names as the index, manually annotated i think.
  # fix...
  #if isinstance(df.index[0],str):
  #  print("Fixing index.")
  #  df.index = range(0,len(df))
  df=fixtheindex(df)
  # plot the x coords and
  # get x and y coordinates
  xco = df.loc[:,idx[:,:,'x']]
  yco = df.loc[:,idx[:,:,'y']]
  # plot it up:
  fig, axes = plt.subplots(nrows=2, ncols=1)
  xco.plot(ax=axes[0])
  yco.plot(ax=axes[1])
  fig.suptitle(fn,fontsize=4)
  axes[0].set_ylabel('x coord')
  axes[1].set_xlabel('frame')
  axes[1].set_ylabel('y coord')
  axes[1].invert_yaxis()
  # save it
  axes[0].axhline(xwall)
  axes[1].axhline(700-ywall)
  fig.savefig(fn.split('.')[0]+'.png')
  #plt.show()

#plotreachkinfile(fn,md.loc[0,'plexi_x'],md.loc[0,'plexi_y'])

# Need to interact with individuall to find peak x. 
if 0:
  ind=0
  plotreachkinfile(md.iloc[ind]['file'],md.loc[ind,'plexi_x'],md.loc[ind,'plexi_y'])
  plt.show()
  fn=md.iloc[ind]['file']
  xwall=md.loc[ind,'plexi_x']
  ywall=md.loc[ind,'plexi_y']

for ind in range(len(md)):
  plotreachkinfile(md.loc[ind,'file'],md.loc[ind,'plexi_x'],md.loc[ind,'plexi_y'])

# just do new inhib ones i'm adding
for ind in range(22,len(md)):
  plotreachkinfile(md.loc[ind,'file'],md.loc[ind,'plexi_x'],md.loc[ind,'plexi_y'])

# just do new inhib w GK 2023-05-31
for ind in range(28,len(md)):
  plotreachkinfile(md.loc[ind,'file'],md.loc[ind,'plexi_x'],md.loc[ind,'plexi_y'])

# just do new controls 15-6-2023
for ind in range((len(md)-4),len(md)):
  plotreachkinfile(md.loc[ind,'file'],md.loc[ind,'plexi_x'],md.loc[ind,'plexi_y'])

#ok let's also export data needed for velocities analysis:
# want output file: type cno minframebef peakframe xmin ymin xpk ypk rchdur dx dy vely goodbad rat file
xmin,ymin,xpk,ypk,rchdur,dx,dy,velx,vely =[],[],[],[],[],[],[],[],[]
for ind in range(len(md)):
  print(md.loc[ind,'file'])
  df=pd.read_csv(md.loc[ind,'file'],index_col=0,header=[0,1,2])
  df=fixtheindex(df)
  df.columns=df.columns.droplevel('scorer')
  xmin.append(df.loc[md['minframebef'][ind],idx[md['marker'][ind],'x']]/pixpermm)
  ymin.append(df.loc[md['minframebef'][ind],idx[md['marker'][ind],'y']]/pixpermm)
  xpk.append(df.loc[md['peakframe'][ind],idx[md['marker'][ind],'x']]/pixpermm)
  ypk.append(df.loc[md['peakframe'][ind],idx[md['marker'][ind],'y']]/pixpermm)
  rchdur.append( (md['peakframe'][ind] - md['minframebef'][ind])/fps )
  dx.append( (xpk[-1]-xmin[-1])/pixpermm  )
  dy.append( (ypk[-1]-ymin[-1])/pixpermm )
  velx.append( dx[-1]/rchdur[-1] )
  vely.append( dy[-1]/rchdur[-1] )
mdwv=md.copy()
mdwv=mdwv.assign(xmin=xmin,ymin=ymin,xpk=xpk,ypk=ypk,rchdur=rchdur,dx=dx,dy=dy,velx=velx,vely=vely)
mdwv.to_csv('reachfiles_generated_wvelocities.csv')

# md=pd.read_csv('reachfiles.csv')
# Make a big plot of all reaches color by treatment.
# %% Okay use peaks to overlay excite in red, control is blue, inhib green.
f=plt.figure(2)
f.clf()
#f.set_figheight(1.32)
#f.set_figwidth(2.87)
#f=plt.figure(figsize=(2.87,1,32))
cols={'inhib':'green','control':'blue','excite':'red','norm':'black'}
subs=[]
# create mapping of unique treatments to themselves
legendlabs = dict(zip(md.loc[:,'type'].unique(),md.loc[:,'type'].unique()))
for ind in range(len(md)):
  rng=range(round((md.loc[ind,'peakframe']-(md.loc[ind,'aroundpeakframes']/2))), \
      round((md.loc[ind,'peakframe']+(md.loc[ind,'aroundpeakframes']/2))))
  #xco=(dfs[ind].loc[:,idx[:,md.loc[ind,'marker'],'x']] - md.loc[ind,'plexi_x'])/md.loc[ind,'pixpermm']
  if md.loc[ind,'goodbad']=='good':
    repdf=md.loc[[ind]*len(rng)].reset_index() # repeated meta entries of md
    repdf['frame']=repdf.index
    newdf=(dfs[ind].loc[rng,idx[:,md.loc[ind,'marker'],'x']].reset_index() - md.loc[ind,'plexi_x'])/md.loc[ind,'pixpermm']
    newdf.columns=newdf.columns.droplevel([0,1])
    newdf['frame']=newdf.index
    outdf=newdf.join(repdf,on='frame',rsuffix='_md').rename({'type':'treatment'},axis='columns')
    #outdf['time']=(outdf['frame']-md.loc[ind,'aroundpeakframes']/2)/fps
    outdf['time']=(outdf['frame'])/fps
    if any(np.isnan(outdf['x'])):
      print('Found nans in ',md.loc[0,'file'], ' interpolating...')
      outdf['x']=outdf['x'].interpolate()
    subs.append(outdf)
    #plt.plot( outdf['time'], outdf['time'], c=cols[md.loc[ind,'type']], label=legendlabs[md.loc[ind,'type']] )
    plt.plot( outdf['time'], outdf['x'], \
      c=cols[md.loc[ind,'type']], label=legendlabs[md.loc[ind,'type']] )
    #plt.plot( outdf['time'], np.array(xco.iloc[rng].droplevel([0,1],axis='columns')), \
    #  c=cols[md.loc[ind,'type']], label=legendlabs[md.loc[ind,'type']] )
    legendlabs[md.loc[ind,'type']]='_'+legendlabs[md.loc[ind,'type']]
#    plt.plot( range(md.loc[ind,'aroundpeakframes']), \
#      xco.loc[ round((md.loc[ind,'peakframe']-(md.loc[ind,'aroundpeakframes']/2))): \
#      round((md.loc[ind,'peakframe']+(md.loc[ind,'aroundpeakframes']/2))-1) ], c=cols[md.loc[ind,'type']])
#plt.axhline(md.loc[1,'plexi_x'])
plt.axhline(0)
plt.xlabel('time (s)')
plt.ylabel('wrist x (mm)')
plt.legend(title='treatment')
plt.title('Individual reaches by treatment')
plt.annotate('Wall', xy=(0.2, 0),  xycoords='data',
            xytext=(0.2, 10), textcoords='data',
            arrowprops=dict(facecolor='black', shrink=0.05),
            horizontalalignment='center', verticalalignment='center',
            )
ad = pd.concat(subs).reset_index()
ad.to_csv('alldata_x.csv')
plt.savefig('indivreach_x.pdf')

# Get one, fill it, manually inspect and tune parameters:
if 0:
  f1=ad[ad.file=='labelledData20230612toRenameUniquely/mg_control2_08_25_11_48_51/CollectedData_gtk.csv']
  plt.plot(f1.time, f1.x, 'ro', ms=5)
  #spl = UnivariateSpline(f1[~np.isnan(f1.x)].time, f1[~np.isnan(f1.x)].x, check_finite=True)
  f1['xi']=f1.x.interpolate()
  plt.plot(f1.time, f1.xi, 'g', lw=3)
  plt.savefig('example_Basic_interpolate.pdf')
  # This was good. Used above.

# %% plot with shaded errors
# Plot the responses for different events and regions
f3=plt.figure(3)
f3.clf()
sns.lineplot(x="time", y="x",ci="sd",hue="treatment",palette=cols,data=ad)
plt.axhline(0)
plt.xlabel('time (s)')
plt.ylabel('wrist x (mm)')
plt.title('Mean $\pm$ S.D. reaches by treatment')
plt.annotate('Wall', xy=(0.2, 0),  xycoords='data',
            xytext=(0.2, 10), textcoords='data',
            arrowprops=dict(facecolor='black', shrink=0.05),
            horizontalalignment='center', verticalalignment='center',
            )
plt.savefig('meansdreach_x.pdf')

# ---- X plot with significance bars ----
f3 = plt.figure(3)
f3.clf()
ax = sns.lineplot(x="time", y="x", ci="sd", hue="treatment", palette=cols, data=dx)
plt.axhline(0)
plt.xlabel('time (s)')
plt.ylabel('Reach distance (x - mm)')
plt.ylabel('')
plt.title('Mean ± S.D. distance by treatment')
plt.annotate('Wall', xy=(0.2, 0), xycoords='data',
             xytext=(0.2, 10), textcoords='data',
             arrowprops=dict(facecolor='black', shrink=0.05),
             ha='center', va='center')

time_axis = np.sort(dx["time"].unique())

# Add spm bars...
import matplotlib.patches as mpatches
def add_spm_bars(ax, spm_results, time_axis, y_offset=0.02, height=0.015,
                 fontsize=7, color="black"):
    """
    Draw horizontal significance bars at the bottom of a Seaborn lineplot
    using SPM cluster outputs (converted from index to time).

    Parameters
    ----------
    ax : matplotlib Axes
    spm_results : list of dicts with 'pair' and 'clusters'
    time_axis : sorted 1-D array of time points
    """
    import numpy as np

    ymin, ymax = ax.get_ylim()
    yrange = ymax - ymin
    base_y = ymin + y_offset * yrange
    spacing = height * yrange * 1.5
    y_current = base_y

    for res in spm_results:
        if not res["clusters"]:
            continue

        # shorten label (control_vs_inhib → C–I)
        parts = res["pair"].split("_vs_")
        label = parts[0][0].upper() + "–" + parts[1][0].upper()

        for cl in res["clusters"]:
            # ✅ FIXED: unpack integers directly
            s_idx, e_idx = int(cl["start"]), int(cl["end"])
            start_t = time_axis[s_idx]
            end_t   = time_axis[e_idx]
            ax.hlines(y_current, start_t, end_t, colors=color, lw=1.8)

        ax.text(time_axis[0] - 0.01*(time_axis[-1]-time_axis[0]),
                y_current, label, fontsize=fontsize, va='center', ha='right')
        y_current += spacing

add_spm_bars(ax, spm_x, time_axis)

plt.tight_layout()
plt.savefig('meansdreach_x_spm.pdf', dpi=300)

# Preliminary look at y coordinates:
#md=pd.read_csv('reachfiles.csv')
# %% Okay use peaks to overlay excite in red, control is blue.
f4=plt.figure(4)
f4.clf()
# USE ABOVE DEF! cols={'inhib':'green','control':'blue','excite':'red'}
subs=[]
# create mapping of unique treatments to themselves
legendlabs = dict(zip(md.loc[:,'type'].unique(),md.loc[:,'type'].unique()))
for ind in range(len(md)):
  rng=range(round((md.loc[ind,'peakframe']-(md.loc[ind,'aroundpeakframes']/2))), \
      round((md.loc[ind,'peakframe']+(md.loc[ind,'aroundpeakframes']/2))))
  #yco=((700-dfs[ind].loc[:,idx[:,md.loc[ind,'marker'],'y']]) - md.loc[ind,'plexi_y'])/md.loc[ind,'pixpermm']
  if md.loc[ind,'goodbad']=='good':
    repdf=md.loc[[ind]*len(rng)].reset_index() # repeated meta entries of md
    repdf['frame']=repdf.index
    newdf=((700-dfs[ind].loc[rng,idx[:,md.loc[ind,'marker'],'y']].reset_index())-md.loc[ind,'plexi_y'])/md.loc[ind,'pixpermm']
    newdf.columns=newdf.columns.droplevel([0,1])
    newdf['frame']=newdf.index
    outdf=newdf.join(repdf,on='frame',rsuffix='_md').rename({'type':'treatment'},axis='columns')
    #outdf['time']=(outdf['frame']-md.loc[ind,'aroundpeakframes']/2)/fps
    outdf['time']=(outdf['frame'])/fps
    if any(np.isnan(outdf['y'])):
      print('Found nans in ',md.loc[ind,'file'], ' interpolating...')
      if md.loc[ind,'file']=='labelledData20230612toRenameUniquely/Rupert_week2_cam2_MG Control 1_2021-08-10_11_08_09_fr_wbgam_h264_nearlossless_safe/CollectedData_gtk.csv':
        outdf['y']=outdf['y'].interpolate(method='bfill')
      else:        
        outdf['y']=outdf['y'].interpolate()
    subs.append(outdf)
    plt.plot( outdf['time'], np.array(outdf['y']), c=cols[md.loc[ind,'type']], label=legendlabs[md.loc[ind,'type']] )
    legendlabs[md.loc[ind,'type']]='_'+legendlabs[md.loc[ind,'type']]
plt.xlabel('time (s)')
plt.ylabel('wrist y (mm)')
plt.axhline(0)
plt.legend(title='treatment')
plt.title('Individual reaches by treatment')
plt.annotate('Slit min height', xy=(0.1, 0),  xycoords='data',
            xytext=(0.1, 20), textcoords='data',
            arrowprops=dict(facecolor='black', shrink=0.05),
            horizontalalignment='center', verticalalignment='center',
            )
ady = pd.concat(subs).reset_index()
ady.to_csv('alldata_y.csv')
plt.savefig('indivreach_y.pdf')

# %% plot with shaded errors
# Plot the responses for different events and regions
f5=plt.figure(5)
f5.clf()
sns.lineplot(x="time", y="y",ci="sd",hue="treatment",palette=cols,data=ady)
#plt.axhline(md.loc[1,'plexi_x'])
plt.xlabel('time (s)')
plt.ylabel('wrist y (mm)')
plt.title('Mean $\pm$ S.D. reaches by treatment')
plt.axhline(0)
#plt.annotate('Wall', xy=(-0.3, 1715),  xycoords='data',
#            xytext=(-0.3, 1800), textcoords='data',
#            arrowprops=dict(facecolor='black', shrink=0.05),
#            horizontalalignment='center', verticalalignment='top',
#            )
plt.annotate('Slit min height', xy=(0.1, 0),  xycoords='data',
            xytext=(0.1, 20), textcoords='data',
            arrowprops=dict(facecolor='black', shrink=0.05),
            horizontalalignment='center', verticalalignment='center',
            )
plt.savefig('meansdreach_y.pdf')

# ---- Y plot with significance bars ----
f5 = plt.figure(5)
f5.clf()
ax = sns.lineplot(x="time", y="y", ci="sd", hue="treatment", palette=cols, data=dy)
plt.xlabel('time (s)')
plt.ylabel('Reach height (y - mm)')
plt.ylabel('')
plt.title('Mean ± S.D. reach height by treatment')
plt.axhline(0)
# move legend to upper right inside plot
ax.legend(loc='upper right', frameon=True, fontsize=8)
plt.annotate('Slit min height', xy=(0.1, 0), xycoords='data',
             xytext=(0.1, 20), textcoords='data',
             arrowprops=dict(facecolor='black', shrink=0.05),
             ha='center', va='center')
add_spm_bars(ax, spm_y, time_axis)

plt.tight_layout()
plt.savefig('meansdreach_y_spm.pdf', dpi=300)

# ChatGPT assisted coding starts here.
# ============================================================
# SPM ANALYSIS OF REACH TRAJECTORIES (X and Y)
# ============================================================
import spm1d
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def run_spm_pairwise(df, value_col, group_col="treatment", time_col="time", alpha=0.05):
    import spm1d, numpy as np, pandas as pd, matplotlib.pyplot as plt
    groups = sorted(df[group_col].unique())
    results = []
    comparisons = [(a,b) for i,a in enumerate(groups) for b in groups[i+1:]]
    x = np.sort(df[time_col].unique())

    # assign unique reach_id if missing
    if "reach_id" not in df.columns:
        df = df.copy()
        df["reach_id"] = df.groupby(group_col).cumcount()

    for g1, g2 in comparisons:
        A = (df[df[group_col]==g1]
             .pivot_table(index="reach_id", columns=time_col, values=value_col)
             .to_numpy())
        B = (df[df[group_col]==g2]
             .pivot_table(index="reach_id", columns=time_col, values=value_col)
             .to_numpy())

        # skip if too few samples
        if A.shape[0] < 2 or B.shape[0] < 2:
            print(f"⚠️ Skipping {g1} vs {g2}: insufficient samples ({A.shape[0]}, {B.shape[0]})")
            continue

        # skip if zero variance (flat traces)
        if np.all(np.std(A, axis=0)==0) or np.all(np.std(B, axis=0)==0):
            print(f"⚠️ Skipping {g1} vs {g2}: zero variance detected")
            continue

        for g in dx["treatment"].unique():
            mat = (
                dx.query("treatment == @g")
                  .pivot_table(index="reach_id", columns="time", values="x")
                  .to_numpy()
            )
            print(g, mat.shape)

        ttest = spm1d.stats.ttest2(A, B, equal_var=True)
        ti = ttest.inference(alpha=alpha, two_tailed=True)
        clusters = [dict(p=cl.p, start=cl.endpoints[0], end=cl.endpoints[1])
                    for cl in ti.clusters if cl.p<alpha]
        results.append(dict(pair=f"{g1}_vs_{g2}", clusters=clusters))

        # plot
        fig, ax = plt.subplots(figsize=(6,3))
        ax.plot(x, A.mean(0), label=g1)
        ax.plot(x, B.mean(0), label=g2)
        for cl in ti.clusters:
            if cl.p < alpha:
                s,e = map(int,cl.endpoints)
                ax.axvspan(x[s],x[e],color='black',alpha=0.2)
        ax.set_title(f"{value_col}: {g1} vs {g2}")
        ax.legend(frameon=False)
        plt.tight_layout()
        plt.savefig(f"spm_{value_col}_{g1}_vs_{g2}.pdf", dpi=300)
        plt.close(fig)

    return results

# Load your data (already aligned to 0–0.8 s or normalized frames)
dx = pd.read_csv("alldata_x.csv")
dy = pd.read_csv("alldata_y.csv")

# --- FILTER ---
dx = dx[dx["goodbad"].str.lower() == "good"].copy()
dy = dy[dy["goodbad"].str.lower() == "good"].copy()

# --- ADD REACH IDs ---
dx["reach_id"] = dx["file"].astype("category").cat.codes
dy["reach_id"] = dy["file"].astype("category").cat.codes

# --- COUNT REACHES PER TREATMENT ---
reach_counts_x = dx.groupby("treatment")["reach_id"].nunique()
reach_counts_y = dy.groupby("treatment")["reach_id"].nunique()

print("Reach counts (X):\n", reach_counts_x)
print("Reach counts (Y):\n", reach_counts_y)

# Run SPM on wrist X
spm_x = run_spm_pairwise(dx, value_col="x", group_col="treatment", time_col="time")

# Run SPM on wrist Y
spm_y = run_spm_pairwise(dy, value_col="y", group_col="treatment", time_col="time")

# Print clusters
import pprint
pprint.pprint(spm_x)
pprint.pprint(spm_y)

# ============================================================
# 2026-xx-xx Clean re-derivation from dfs[] + md: markers x/y
# and shoulder-y min/median/max summaries + boxplots
# ============================================================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

def _drop_scorer_if_present(df):
    """DeepLabCut often has (scorer, bodypart, coord). We don't want scorer."""
    if isinstance(df.columns, pd.MultiIndex):
        # Drop by name if present; otherwise drop level 0 conservatively if it looks like scorer
        if "scorer" in df.columns.names:
            return df.copy().set_axis(df.columns.droplevel("scorer"), axis=1)
        # Heuristic: if 3 levels and last level includes x/y/likelihood, then level0 is scorer
        if df.columns.nlevels >= 3:
            lvl_last = set(map(str, df.columns.get_level_values(-1)))
            if {"x", "y"}.issubset(lvl_last):
                return df.copy().set_axis(df.columns.droplevel(0), axis=1)
    return df

def _find_coord_level(cols_mi):
    """Return index of the MultiIndex level that contains x/y (coords)."""
    for li in range(cols_mi.nlevels):
        vals = set(map(str, cols_mi.get_level_values(li)))
        if {"x", "y"}.issubset(vals):
            return li
    raise ValueError("Could not find coord level containing {'x','y'} in dataframe columns.")

def _find_bodypart_level(cols_mi, coord_level):
    """Assume bodypart level is the one immediately before coord level (common DLC layout)."""
    if coord_level == 0:
        raise ValueError("coord_level is 0; cannot infer bodypart level.")
    return coord_level - 1

def _get_bodypart_name(cols_mi, bodypart_level, target_name):
    """Case-insensitive match of a bodypart name in the specified level."""
    target = str(target_name).lower()
    candidates = list(pd.unique(cols_mi.get_level_values(bodypart_level)))
    for c in candidates:
        if str(c).lower() == target:
            return c
    # also allow loose match (e.g. 'Shoulder' vs 'shoulder', or extra spaces)
    for c in candidates:
        if str(c).lower().strip() == target.strip():
            return c
    return None

def _extract_series_xy(df, marker_name, frames):
    """
    Extract x,y series for marker_name from a DLC dataframe with MultiIndex columns.
    Returns (x, y) as float arrays (may include NaNs).
    """
    df2 = _drop_scorer_if_present(df)
    if not isinstance(df2.columns, pd.MultiIndex):
        raise ValueError("Expected MultiIndex columns (bodypart, coord) after dropping scorer.")

    coord_level = _find_coord_level(df2.columns)
    bodypart_level = _find_bodypart_level(df2.columns, coord_level)

    bp = _get_bodypart_name(df2.columns, bodypart_level, marker_name)
    if bp is None:
        # some files might use different capitalization; try a couple variants
        bp = _get_bodypart_name(df2.columns, bodypart_level, marker_name.lower())
    if bp is None:
        bp = _get_bodypart_name(df2.columns, bodypart_level, marker_name.capitalize())

    if bp is None:
        raise KeyError(f"Marker '{marker_name}' not found in dataframe columns.")

    # Build selectors for x/y
    # We want: columns where (bodypart_level==bp) and (coord_level=='x'/'y')
    cols_x = [c for c in df2.columns if (str(c[bodypart_level]).lower() == str(bp).lower()
                                        and str(c[coord_level]).lower() == "x")]
    cols_y = [c for c in df2.columns if (str(c[bodypart_level]).lower() == str(bp).lower()
                                        and str(c[coord_level]).lower() == "y")]
    if len(cols_x) != 1 or len(cols_y) != 1:
        raise KeyError(f"Marker '{marker_name}': expected 1 x and 1 y column; got {len(cols_x)} x, {len(cols_y)} y.")

    x = df2.loc[frames, cols_x[0]].astype(float).to_numpy()
    y = df2.loc[frames, cols_y[0]].astype(float).to_numpy()
    return x, y

def _interp_nan_1d(arr):
    """
    Interpolate NaNs in 1D array.
    If NaNs at start, backfill first (like your special-case safety), then interpolate.
    """
    s = pd.Series(arr)
    if s.isna().any():
        # If leading NaNs, bfill first so interpolate has an anchor
        if pd.isna(s.iloc[0]):
            s = s.fillna(method="bfill")
        s = s.interpolate()
    return s.to_numpy()

def build_markers_timeseries_redo(
    dfs,
    md,
    markers=("wrist", "elbow", "shoulder"),
    fps=250,
    y_image_height_px=700,
    only_good=True,
    use_window=True
):
    """
    Re-derive per-frame marker x/y trajectories (mm) for each reach (md row).
    Uses md.plexi_x/plexi_y and md.pixpermm for normalization, same as your prior derivation.

    Returns:
      df_frame_redo: one row per frame per reach, with marker_x/marker_y columns.
    """
    rows = []
    # reach_id from file path: stable + human-readable later
    file_to_reachid = {}

    for ind in range(len(md)):
        if only_good and (str(md.loc[ind, "goodbad"]).lower() != "good"):
            continue

        fn = md.loc[ind, "file"]
        if fn not in file_to_reachid:
            file_to_reachid[fn] = len(file_to_reachid)
        reach_id = file_to_reachid[fn]

        df = dfs[ind]
        # window frames around peakframe like your earlier code
        if use_window:
            peak = float(md.loc[ind, "peakframe"])
            halfwin = float(md.loc[ind, "aroundpeakframes"]) / 2.0
            f0 = int(round(peak - halfwin))
            f1 = int(round(peak + halfwin))
            frames = list(range(f0, f1))
        else:
            frames = list(df.index)

        # clamp to available indices
        frames = [f for f in frames if (f >= 0 and f < len(df))]

        # per-frame base record
        n = len(frames)
        base = pd.DataFrame({
            "reach_id": reach_id,
            "file": fn,
            "rat": md.loc[ind, "rat"] if "rat" in md.columns else np.nan,
            "treatment": md.loc[ind, "type"] if "type" in md.columns else md.loc[ind, "treatment"],
            "frame_src": frames,              # original frame numbers in the file
            "frame": np.arange(n),            # 0..N-1 within the reach window
        })
        base["time"] = base["frame"] / float(fps)

        # normalize factors
        plexi_x = float(md.loc[ind, "plexi_x"])
        plexi_y = float(md.loc[ind, "plexi_y"])
        pixpermm = float(md.loc[ind, "pixpermm"])

        # extract each marker
        for m in markers:
            # handle shoulder vs Shoulder transparently by passing 'shoulder'
            mkey = str(m).strip()
            try:
                x_px, y_px = _extract_series_xy(df, mkey, frames)
            except KeyError:
                # if marker isn't present in this df, fill with NaNs and continue
                x_px = np.full(n, np.nan)
                y_px = np.full(n, np.nan)

            # convert to mm using same conventions as earlier:
            # x: (x - plexi_x)/pixpermm
            x_mm = (x_px - plexi_x) / pixpermm
            # y: ((y_image_height - y) - plexi_y)/pixpermm
            y_mm = ((y_image_height_px - y_px) - plexi_y) / pixpermm

            # interpolate NaNs like your earlier logic (with safe bfill at start)
            x_mm = _interp_nan_1d(x_mm)
            y_mm = _interp_nan_1d(y_mm)

            base[f"{mkey.lower()}_x"] = x_mm
            base[f"{mkey.lower()}_y"] = y_mm

        rows.append(base)

    df_frame_redo = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    return df_frame_redo

def summarize_shoulder_y_redo(df_frame_redo):
    """
    Build per-reach summary with min/median/max shoulder_y.
    Returns:
      df_shoulder_summary: one row per reach_id
      df_shoulder_long: melted long format for plotting
    """
    if "shoulder_y" not in df_frame_redo.columns:
        raise KeyError("df_frame_redo is missing 'shoulder_y' column. Did you include marker 'shoulder' in markers=?")

    gcols = ["reach_id", "treatment", "rat", "file"]
    df_sum = (df_frame_redo
              .groupby(gcols, as_index=False)
              .agg(shoulder_y_min=("shoulder_y", "min"),
                   shoulder_y_median=("shoulder_y", "median"),
                   shoulder_y_max=("shoulder_y", "max")))

    df_long = df_sum.melt(
        id_vars=gcols,
        value_vars=["shoulder_y_min", "shoulder_y_median", "shoulder_y_max"],
        var_name="stat",
        value_name="shoulder_y_mm"
    )
    # nicer stat labels
    df_long["stat"] = df_long["stat"].map({
        "shoulder_y_min": "min",
        "shoulder_y_median": "median",
        "shoulder_y_max": "max"
    })
    return df_sum, df_long

def plot_shoulder_y_boxplots(df_shoulder_long, outfile="shoulder_y_min_median_max_by_treatment_redo.pdf"):
    """
    Boxplots of shoulder_y (min/median/max) vs treatment.
    """
    plt.figure(figsize=(6, 3.2))
    ax = sns.boxplot(data=df_shoulder_long, x="treatment", y="shoulder_y_mm", hue="stat")
    # optional: show points
    sns.stripplot(data=df_shoulder_long, x="treatment", y="shoulder_y_mm", hue="stat",
                  dodge=True, alpha=0.5, linewidth=0, ax=ax)
    # fix double legend caused by stripplot
    handles, labels = ax.get_legend_handles_labels()
    # keep first 3 entries only (min/median/max)
    ax.legend(handles[:3], labels[:3], title="", loc="best", frameon=True, fontsize=8)

    ax.set_xlabel("Treatment")
    ax.set_ylabel("Shoulder height (mm)")
    ax.set_title("Shoulder height by reach (min/median/max)")
    plt.tight_layout()
    plt.savefig(outfile, dpi=300)
    plt.close()

# ----------------------------
# RUN IT (creates new dataframes; does not overwrite your old ones)
# ----------------------------

# 1) Re-derive per-frame marker trajectories (redo)
df_frame_redo = build_markers_timeseries_redo(
    dfs=dfs,
    md=md,
    markers=("wrist", "elbow", "shoulder"),
    fps=fps,                 # uses your existing fps variable in script
    y_image_height_px=700,   # matches your earlier convention; change if needed
    only_good=True,
    use_window=True
)

df_frame_redo.to_csv("alldata_markers_xy_redo.csv", index=False)

# 2) Per-reach shoulder-y min/median/max summary (redo)
df_shoulder_sum_redo, df_shoulder_long_redo = summarize_shoulder_y_redo(df_frame_redo)
df_shoulder_sum_redo.to_csv("shoulder_y_minmedmax_by_reach_redo.csv", index=False)
df_shoulder_long_redo.to_csv("shoulder_y_minmedmax_long_redo.csv", index=False)

# 3) Plot boxplots
plot_shoulder_y_boxplots(df_shoulder_long_redo, outfile="shoulder_y_minmedmax_by_treatment_redo.pdf")

## ====================================== GENERALIZED PLOTTER ========================================

def summarize_marker_coord_minmedmax(df_frame, coord_col):
    """
    coord_col example: 'shoulder_y', 'shoulder_x', 'elbow_x', 'elbow_y'
    Returns:
      df_sum: one row per reach with min/median/max
      df_long: long-form for plotting
    """
    required = {"reach_id", "treatment", "rat", "file", coord_col}
    missing = required - set(df_frame.columns)
    if missing:
        raise KeyError(f"df_frame is missing columns: {missing}")

    gcols = ["reach_id", "treatment", "rat", "file"]
    df_sum = (df_frame
              .groupby(gcols, as_index=False)
              .agg(min_val=(coord_col, "min"),
                   median_val=(coord_col, "median"),
                   max_val=(coord_col, "max")))

    df_long = df_sum.melt(
        id_vars=gcols,
        value_vars=["min_val", "median_val", "max_val"],
        var_name="stat",
        value_name="value_mm"
    )
    df_long["stat"] = df_long["stat"].map({"min_val": "min", "median_val": "median", "max_val": "max"})
    df_long["coord"] = coord_col
    return df_sum, df_long


def plot_minmedmax_boxplot(df_long, outfile, ylabel=None, title=None):
    """
    Boxplot of min/median/max vs treatment for a given coord.
    """
    plt.figure(figsize=(6, 3.2))
    ax = sns.boxplot(data=df_long, x="treatment", y="value_mm", hue="stat")
    sns.stripplot(data=df_long, x="treatment", y="value_mm", hue="stat",
                  dodge=True, alpha=0.5, linewidth=0, ax=ax)

    # fix double legend caused by stripplot
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[:3], labels[:3], title="", loc="best", frameon=True, fontsize=8)

    ax.set_xlabel("Treatment")
    ax.set_ylabel(ylabel if ylabel else "Value (mm)")
    ax.set_title(title if title else df_long["coord"].iloc[0])
    plt.tight_layout()
    plt.savefig(outfile, dpi=300)
    plt.close()


def export_and_plot_minmedmax_suite(df_frame, coord_cols, prefix="redo"):
    """
    For each coord col, export per-reach summary + long df, and plot boxplots.
    """
    all_long = []
    for coord_col in coord_cols:
        df_sum, df_long = summarize_marker_coord_minmedmax(df_frame, coord_col)

        # CSV exports
        df_sum.to_csv(f"{coord_col}_minmedmax_by_reach_{prefix}.csv", index=False)
        df_long.to_csv(f"{coord_col}_minmedmax_long_{prefix}.csv", index=False)

        # Boxplot export
        title = f"{coord_col.replace('_', ' ').title()} by reach (min/median/max)"
        ylabel = f"{coord_col.split('_')[0].title()} {coord_col.split('_')[1]} (mm)"
        plot_minmedmax_boxplot(
            df_long,
            outfile=f"{coord_col}_minmedmax_by_treatment_{prefix}.pdf",
            ylabel=ylabel,
            title=title
        )
        all_long.append(df_long)

    df_all_long = pd.concat(all_long, ignore_index=True) if all_long else pd.DataFrame()
    df_all_long.to_csv(f"all_minmedmax_long_{prefix}.csv", index=False)
    return df_all_long


# ----------------------------
# RUN summaries/boxplots for requested coords
# ----------------------------
coords_to_do = ["shoulder_y", "shoulder_x", "elbow_x", "elbow_y"]
df_all_minmedmax_long_redo = export_and_plot_minmedmax_suite(df_frame_redo, coords_to_do, prefix="redo")

##============================== SANITY CHECK INDIV REACH TIME SERIES PLOTS ===========================
def plot_individual_reaches(df_frame, coord_col, outfile, palette=None, alpha=0.35, lw=1.0):
    """
    Overlaid time series: one line per reach_id, colored by treatment.
    """
    required = {"time", "reach_id", "treatment", coord_col}
    missing = required - set(df_frame.columns)
    if missing:
        raise KeyError(f"df_frame is missing columns: {missing}")

    plt.figure(figsize=(6.5, 3.3))
    ax = sns.lineplot(
        data=df_frame,
        x="time", y=coord_col,
        hue="treatment",
        units="reach_id",
        estimator=None,          # <-- key: plot each reach, no averaging
        palette=palette,
        alpha=alpha,
        linewidth=lw
    )
    ax.set_xlabel("time (s)")
    ax.set_ylabel(f"{coord_col.replace('_', ' ')} (mm)")
    ax.set_title(f"Individual reaches: {coord_col.replace('_', ' ')}")
    ax.legend(loc="best", frameon=True, fontsize=8)

    plt.tight_layout()
    plt.savefig(outfile, dpi=300)
    plt.close()


def plot_individual_reaches_suite(df_frame, coord_cols, prefix="redo", palette=None):
    for coord_col in coord_cols:
        plot_individual_reaches(
            df_frame,
            coord_col=coord_col,
            outfile=f"indivreaches_{coord_col}_{prefix}.pdf",
            palette=palette
        )

# ----------------------------
# RUN individual-overlay plots
# ----------------------------
coords_to_plot = ["shoulder_x", "shoulder_y", "elbow_x", "elbow_y"]
cols={'inhib':'green','control':'blue','excite':'red','norm':'black'}
plot_individual_reaches_suite(df_frame_redo, coords_to_plot, prefix="redo", palette=cols if "cols" in globals() else None)

## =================================== Delta shoulder/wrist and elbow joint angle ===========================
# ============================================================
# Derived kinematics: wrist-shoulder deltas + elbow angle (2D)
# + indiv + mean±SD plots
# ============================================================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

def add_wrist_shoulder_deltas(df_frame, wrist_prefix="wrist", shoulder_prefix="shoulder"):
    """
    Adds deltax/deltay: wrist - shoulder in mm.
    """
    df = df_frame.copy()
    wx, wy = f"{wrist_prefix}_x", f"{wrist_prefix}_y"
    sx, sy = f"{shoulder_prefix}_x", f"{shoulder_prefix}_y"
    missing = [c for c in [wx, wy, sx, sy] if c not in df.columns]
    if missing:
        raise KeyError(f"Missing required columns for deltas: {missing}")

    df["deltax_ws"] = df[wx] - df[sx]
    df["deltay_ws"] = df[wy] - df[sy]
    return df


def add_elbow_angle_2d(df_frame, shoulder_prefix="shoulder", elbow_prefix="elbow", wrist_prefix="wrist",
                       out_col="elbow_angle_deg"):
    """
    Computes 2D elbow joint angle at the elbow using vectors:
      u = shoulder - elbow
      v = wrist - elbow

    Angle = arctan2(|u x v|, u · v) in degrees, range [0, 180].
    (2D cross product magnitude is |ux*vy - uy*vx|.)
    """
    df = df_frame.copy()

    sx, sy = f"{shoulder_prefix}_x", f"{shoulder_prefix}_y"
    ex, ey = f"{elbow_prefix}_x", f"{elbow_prefix}_y"
    wx, wy = f"{wrist_prefix}_x", f"{wrist_prefix}_y"
    missing = [c for c in [sx, sy, ex, ey, wx, wy] if c not in df.columns]
    if missing:
        raise KeyError(f"Missing required columns for elbow angle: {missing}")

    ux = df[sx] - df[ex]
    uy = df[sy] - df[ey]
    vx = df[wx] - df[ex]
    vy = df[wy] - df[ey]

    dot = ux * vx + uy * vy
    cross = ux * vy - uy * vx
    angle = np.degrees(np.arctan2(np.abs(cross), dot))

    # If any degenerate frames (zero-length vectors), angle can be NaN; keep it as NaN.
    df[out_col] = angle
    return df


def plot_individual_reaches_generic(df_frame, y_col, outfile, palette=None, alpha=0.35, lw=1.0,
                                   title=None, ylabel=None, legend_loc="best"):
    """
    Overlay all reaches: one line per reach_id, color by treatment.
    """
    required = {"time", "reach_id", "treatment", y_col}
    missing = required - set(df_frame.columns)
    if missing:
        raise KeyError(f"df_frame is missing columns: {missing}")

    plt.figure(figsize=(6.5, 3.3))
    ax = sns.lineplot(
        data=df_frame,
        x="time", y=y_col,
        hue="treatment",
        units="reach_id",
        estimator=None,
        palette=palette,
        alpha=alpha,
        linewidth=lw
    )
    ax.set_xlabel("time (s)")
    ax.set_ylabel(ylabel if ylabel else y_col)
    ax.set_title(title if title else f"Individual reaches: {y_col}")
    ax.legend(loc=legend_loc, frameon=True, fontsize=8)
    plt.tight_layout()
    plt.savefig(outfile, dpi=300)
    plt.close()


def plot_mean_sd_generic(df_frame, y_col, outfile, palette=None,
                         title=None, ylabel=None, legend_loc="best"):
    """
    Mean ± SD by treatment over time.
    """
    required = {"time", "treatment", y_col}
    missing = required - set(df_frame.columns)
    if missing:
        raise KeyError(f"df_frame is missing columns: {missing}")

    plt.figure(figsize=(6.5, 3.3))
    ax = sns.lineplot(
        data=df_frame,
        x="time", y=y_col,
        hue="treatment",
        ci="sd",
        palette=palette
    )
    ax.set_xlabel("time (s)")
    ax.set_ylabel(ylabel if ylabel else y_col)
    ax.set_title(title if title else f"Mean ± SD: {y_col}")
    ax.legend(loc=legend_loc, frameon=True, fontsize=8)
    plt.tight_layout()
    plt.savefig(outfile, dpi=300)
    plt.close()

# ----------------------------
# RUN: add deltas + elbow angle
# ----------------------------

df_frame_redo2 = add_wrist_shoulder_deltas(df_frame_redo)
df_frame_redo2 = add_elbow_angle_2d(df_frame_redo2, out_col="elbow_angle_deg")

# sanity exports
df_frame_redo2.to_csv("alldata_markers_xy_redo_plus_deltas_angle.csv", index=False)

# ----------------------------
# PLOTS: wrist-shoulder deltas (indiv overlays)
# ----------------------------

palette_use = cols if "cols" in globals() else None

plot_individual_reaches_generic(
    df_frame_redo2, "deltax_ws",
    outfile="indivreaches_deltax_ws_redo.pdf",
    palette=palette_use,
    title="Individual reaches: wrist–shoulder Δx",
    ylabel="wrist – shoulder Δx (mm)",
    legend_loc="best"
)
plot_individual_reaches_generic(
    df_frame_redo2, "deltay_ws",
    outfile="indivreaches_deltay_ws_redo.pdf",
    palette=palette_use,
    title="Individual reaches: wrist–shoulder Δy",
    ylabel="wrist – shoulder Δy (mm)",
    legend_loc="best"
)

# optional: mean±SD for deltas too (nice to have)
plot_mean_sd_generic(
    df_frame_redo2, "deltax_ws",
    outfile="meansd_deltax_ws_redo.pdf",
    palette=palette_use,
    title="Mean ± SD: wrist–shoulder Δx",
    ylabel="wrist – shoulder Δx (mm)",
    legend_loc="best"
)
plot_mean_sd_generic(
    df_frame_redo2, "deltay_ws",
    outfile="meansd_deltay_ws_redo.pdf",
    palette=palette_use,
    title="Mean ± SD: wrist–shoulder Δy",
    ylabel="wrist – shoulder Δy (mm)",
    legend_loc="best"
)

# ----------------------------
# PLOTS: elbow angle (indiv + mean±SD)
# ----------------------------

plot_individual_reaches_generic(
    df_frame_redo2, "elbow_angle_deg",
    outfile="indivreaches_elbow_angle_redo.pdf",
    palette=palette_use,
    title="Individual reaches: elbow angle (2D)",
    ylabel="Elbow angle (deg)",
    legend_loc="best"
)

plot_mean_sd_generic(
    df_frame_redo2, "elbow_angle_deg",
    outfile="meansd_elbow_angle_redo.pdf",
    palette=palette_use,
    title="Mean ± SD: elbow angle (2D)",
    ylabel="Elbow angle (deg)",
    legend_loc="best"
)

## ==================================== DISTANCES OF EACH JOIINT TO PELLET ===========================

# ============================================================
# Distance-to-pellet (Euclidean) for wrist/elbow/shoulder
# Pellet assumed at (0,0) in mm coordinates.
# ============================================================

import numpy as np

def add_distance_to_pellet(df_frame, marker_prefix, pellet_x=0.0, pellet_y=0.0, out_col=None):
    """
    Adds Euclidean distance from marker (x,y) to pellet (pellet_x, pellet_y).
    """
    df = df_frame.copy()
    mx = f"{marker_prefix}_x"
    my = f"{marker_prefix}_y"
    if mx not in df.columns or my not in df.columns:
        raise KeyError(f"Missing columns for marker '{marker_prefix}': need {mx}, {my}")

    if out_col is None:
        out_col = f"{marker_prefix}_dist2pellet"

    dx = df[mx] - pellet_x
    dy = df[my] - pellet_y
    df[out_col] = np.sqrt(dx*dx + dy*dy)
    return df


# --- compute distances for all 3 markers ---
df_frame_redo3 = df_frame_redo2.copy() if "df_frame_redo2" in globals() else df_frame_redo.copy()

for m in ["wrist", "elbow", "shoulder"]:
    df_frame_redo3 = add_distance_to_pellet(df_frame_redo3, m, pellet_x=0.0, pellet_y=0.0)

# export for sanity
df_frame_redo3.to_csv("alldata_markers_xy_redo_plus_deltas_angle_dist2pellet.csv", index=False)

palette_use = cols if "cols" in globals() else None

# --- plots: individual reaches (overlay) ---
for m in ["wrist", "elbow", "shoulder"]:
    ycol = f"{m}_dist2pellet"
    plot_individual_reaches_generic(
        df_frame_redo3, ycol,
        outfile=f"indivreaches_{ycol}_redo.pdf",
        palette=palette_use,
        title=f"Individual reaches: {m} distance to pellet",
        ylabel=f"{m} distance to pellet (mm)",
        legend_loc="best"
    )

# --- plots: mean ± SD ---
for m in ["wrist", "elbow", "shoulder"]:
    ycol = f"{m}_dist2pellet"
    plot_mean_sd_generic(
        df_frame_redo3, ycol,
        outfile=f"meansd_{ycol}_redo.pdf",
        palette=palette_use,
        title=f"Mean ± SD: {m} distance to pellet",
        ylabel=f"{m} distance to pellet (mm)",
        legend_loc="best"
    )

# ============================= DO STATS ON THOSE FOUR COORDINATES ============================================================

# ============================================================
# Nonparametric stats: Kruskal–Wallis + posthoc Mann–Whitney
# for min / median / max summaries across treatments
# ============================================================

import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu, 
from itertools import combinations
from statsmodels.stats.multitest import multipletests

ALPHA = 0.05
TREATMENT_ORDER = ["excite", "control", "inhib", "norm"]
COORDS = ["shoulder_x", "elbow_x", "shoulder_y", "elbow_y"]
STATS = ["min", "median", "max"]

def run_nonparametric_stats(df_long,
                            coords=COORDS,
                            stats=STATS,
                            treatment_col="treatment",
                            value_col="value_mm",
                            coord_col="coord",
                            stat_col="stat",
                            alpha=ALPHA):
    """
    Runs Kruskal–Wallis across treatments for each coord/stat,
    followed by pairwise Mann–Whitney U tests with Holm correction.
    """

    results = []

    for coord in coords:
        for st in stats:
            sub = df_long.query("coord == @coord and stat == @st")

            groups = []
            labels = []
            for t in TREATMENT_ORDER:
                vals = sub.loc[sub[treatment_col] == t, value_col].dropna()
                if len(vals) > 0:
                    groups.append(vals.values)
                    labels.append(t)

            if len(groups) < 2:
                continue

            # --- omnibus test ---
            H, p_kw = kruskal(*groups)

            print(f"\n=== {coord.upper()} | {st.upper()} ===")
            print(f"Kruskal–Wallis H = {H:.3f}, p = {p_kw:.4g}")

            # --- post hoc only if significant ---
            if p_kw < alpha:
                print("Post hoc Mann–Whitney U (Holm-corrected):")

                pvals = []
                pairs = []

                for a, b in combinations(labels, 2):
                    va = sub.loc[sub[treatment_col] == a, value_col].dropna()
                    vb = sub.loc[sub[treatment_col] == b, value_col].dropna()
                    U, p = mannwhitneyu(va, vb, alternative="two-sided")
                    pvals.append(p)
                    pairs.append((a, b))

                reject, p_corr, _, _ = multipletests(
                    pvals, alpha=alpha, method="holm"
                )

                for (a, b), p_raw, p_c, r in zip(pairs, pvals, p_corr, reject):
                    sig = "*" if r else "ns"
                    print(f"  {a:>7s} vs {b:<7s}  p_raw={p_raw:.4g}  p_adj={p_c:.4g}  {sig}")

            else:
                print("No significant omnibus effect (post hoc skipped).")

            results.append({
                "coord": coord,
                "stat": st,
                "H": H,
                "p_kw": p_kw
            })

    return pd.DataFrame(results)

# ----------------------------
# RUN STATS
# ----------------------------

stats_summary = run_nonparametric_stats(df_all_minmedmax_long_redo)
stats_summary.to_csv("nonparametric_stats_summary.csv", index=False)

#========== helper for overbars

from scipy.stats import kruskal, mannwhitneyu
from itertools import combinations
from statsmodels.stats.multitest import multipletests

def p_to_stars(p):
    if p < 1e-4: return "****"
    if p < 1e-3: return "***"
    if p < 1e-2: return "**"
    if p < 5e-2: return "*"
    return "ns"

def compute_kw_and_posthoc(df_long, coords, stats=("min","median","max"),
                           treat_order=("excite","control","inhib","norm"),
                           alpha=0.05):
    """
    Returns dict keyed by (coord, stat) with:
      - 'kw_p'
      - 'pairs': list of dict {a,b,p_raw,p_adj,stars,reject}
    """
    out = {}
    for coord in coords:
        for st in stats:
            sub = df_long.query("coord == @coord and stat == @st").copy()
            # ensure order
            groups = []
            labels = []
            for t in treat_order:
                vals = sub.loc[sub["treatment"] == t, "value_mm"].dropna().values
                if len(vals) > 0:
                    groups.append(vals)
                    labels.append(t)

            if len(groups) < 2:
                continue

            H, p_kw = kruskal(*groups)

            pairs = []
            if p_kw < alpha:
                pvals = []
                pair_lbls = []
                for a, b in combinations(labels, 2):
                    va = sub.loc[sub["treatment"] == a, "value_mm"].dropna().values
                    vb = sub.loc[sub["treatment"] == b, "value_mm"].dropna().values
                    U, p = mannwhitneyu(va, vb, alternative="two-sided")
                    pvals.append(p)
                    pair_lbls.append((a,b))

                reject, p_adj, _, _ = multipletests(pvals, alpha=alpha, method="holm")
                for (a,b), pr, pa, r in zip(pair_lbls, pvals, p_adj, reject):
                    pairs.append(dict(a=a, b=b, p_raw=pr, p_adj=pa, reject=bool(r), stars=p_to_stars(pa)))

            out[(coord, st)] = dict(kw_p=float(p_kw), pairs=pairs)
    return out

#============ bar plotters:

def draw_bracket_OLD(ax, x1, x2, y, h, text, lw=1.5, fs=9):
    """
    Draws a bracket from x1 to x2 at height y with bracket height h, and places text above.
    """
    ax.plot([x1, x1, x2, x2], [y, y+h, y+h, y], color="#111111", lw=lw, clip_on=False)
    ax.text((x1+x2)/2, y+h*0.02, text, ha="center", va="bottom", color="#111111", fontsize=fs, clip_on=False)

def add_prism_brackets_for_panel_OLD(ax, sub, stats_result, coord,
                                 treat_order=("excite","control","inhib","norm"),
                                 offsets=None,
                                 alpha=0.05,
                                 max_pairs_per_stat=6,
                                 use_p99_for_data_max=True):
    """
    Draws brackets only when there are significant pairwise results.
    Expands ylim minimally (only if needed).
    """
    import numpy as np

    if offsets is None:
        offsets = {"min": -0.25, "median": 0.0, "max": 0.25}

    xmap = {t:i for i,t in enumerate(treat_order)}

    # Current y scale before adding brackets
    ymin, ymax = ax.get_ylim()
    yr = ymax - ymin if ymax > ymin else 1.0

    vals = sub["value_mm"].to_numpy()
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return

    # More robust "top of data" so a single outlier doesn't blow the figure up
    data_max = np.nanpercentile(vals, 99) if use_p99_for_data_max else np.nanmax(vals)

    # Bracket geometry
    base_pad = 0.04 * yr   # small space above data
    step = 0.2 * yr       # per stacked bracket
    h = 0.02 * yr          # bracket height
    lane_gap = 0.36 * yr   # separation between min/median/max lanes

    # Start a little above the data
    base_y = data_max + base_pad

    drew_any = False
    max_y_used = ymax

    for i_st, st in enumerate(("min","median","max")):
        key = (coord, st)
        if key not in stats_result:
            continue

        pairs = [p for p in stats_result[key]["pairs"] if p.get("reject", False)]
        if not pairs:
            continue

        pairs = sorted(pairs, key=lambda d: d["p_adj"])[:max_pairs_per_stat]

        y = base_y + i_st * lane_gap
        for p in pairs:
            a, b = p["a"], p["b"]
            if a not in xmap or b not in xmap:
                continue
            x1 = xmap[a] + offsets[st]
            x2 = xmap[b] + offsets[st]
            if x2 < x1:
                x1, x2 = x2, x1

            draw_bracket(ax, x1, x2, y, h, p["stars"], lw=1.4, fs=9)
            drew_any = True
            max_y_used = max(max_y_used, y + h)
            y += step

        max_y_used = max(max_y_used, y)

    # ✅ Only expand ylim if we actually drew brackets
    if drew_any:
        ax.set_ylim(ymin, max_y_used + 0.03 * yr)

def p_to_stars(p):
    if p < 1e-4: return "****"
    if p < 1e-3: return "***"
    if p < 1e-2: return "**"
    if p < 5e-2: return "*"
    return "ns"

def _overlaps(seg1, seg2, pad=0.0):
    # True if [a,b] overlaps [c,d] with optional padding
    a,b = seg1
    c,d = seg2
    return not (b + pad <= c or d + pad <= a)

def draw_bracket(ax, x1, x2, y, h, text, lw=1.4, fs=9, star_on_bracket=True):
    ax.plot([x1, x1, x2, x2], [y, y+h, y+h, y], color="#111111", lw=lw, clip_on=False)
    if 0:
      if star_on_bracket:
          # sit right on the top bar
          ax.text((x1+x2)/2, y+h*0.55, text, ha="center", va="bottom",
                  color="#111111", fontsize=fs, clip_on=False)
      else:
          ax.text((x1+x2)/2, y+h*1.15, text, ha="center", va="bottom",
                  color="#111111", fontsize=fs, clip_on=False)

def compile_brackets_for_panel(stats_result, coord,
                               treat_order=("excite","control","inhib","norm"),
                               offsets=None,
                               max_pairs_per_stat=6,
                               only_vs_control=False):
    """
    Returns list of brackets: dicts with x1,x2,stars,p_adj,stat
    All x positions already include the stat offset.
    """
    if offsets is None:
        offsets = {"min": -0.25, "median": 0.0, "max": 0.25}

    xmap = {t:i for i,t in enumerate(treat_order)}
    brackets = []

    for st in ("min","median","max"):
        key = (coord, st)
        if key not in stats_result:
            continue
        pairs = [p for p in stats_result[key]["pairs"] if p.get("reject", False)]
        if not pairs:
            continue

        if only_vs_control:
            pairs = [p for p in pairs if ("control" in (p["a"], p["b"]))]

        pairs = sorted(pairs, key=lambda d: d["p_adj"])[:max_pairs_per_stat]

        for p in pairs:
            a,b = p["a"], p["b"]
            if a not in xmap or b not in xmap:
                continue
            x1 = xmap[a] + offsets[st]
            x2 = xmap[b] + offsets[st]
            if x2 < x1:
                x1, x2 = x2, x1
            brackets.append(dict(
                x1=float(x1), x2=float(x2),
                stars=p["stars"], p_adj=float(p["p_adj"]),
                stat=st
            ))

    # Sort: draw "more significant" first (or narrower first). Narrower-first often reduces collisions.
    brackets.sort(key=lambda d: (d["x2"]-d["x1"], d["p_adj"]))
    return brackets

def place_and_draw_brackets(ax, brackets, sub_values,
                            level_step=0.07, h_frac=0.02,
                            base_pad=0.04, overlap_pad=0.02,
                            max_levels=12):
    """
    Place brackets in levels to avoid overlaps.
    - level_step: vertical spacing between levels, as fraction of y-range
    - overlap_pad: small x padding so almost-touching brackets don't share a level
    """
    import numpy as np

    ymin, ymax = ax.get_ylim()
    yr = ymax - ymin if ymax > ymin else 1.0

    vals = np.asarray(sub_values)
    vals = vals[np.isfinite(vals)]
    if vals.size == 0 or len(brackets) == 0:
        return  # nothing to do

    data_top = np.nanpercentile(vals, 99)
    base_y = max(ymax, data_top) + base_pad * yr
    h = h_frac * yr
    step = level_step * yr

    # levels[i] = list of segments already placed at that level
    levels = []

    # assign each bracket to the lowest non-overlapping level
    for b in brackets:
        seg = (b["x1"], b["x2"])
        placed = False
        for li, segs in enumerate(levels):
            if all(not _overlaps(seg, s, pad=overlap_pad) for s in segs):
                levels[li].append(seg)
                b["level"] = li
                placed = True
                break
        if not placed:
            if len(levels) >= max_levels:
                # if too many, drop the rest (keeps figure from exploding)
                b["level"] = None
                continue
            levels.append([seg])
            b["level"] = len(levels) - 1

    # draw
    max_y_used = ymax
    for b in brackets:
        if b.get("level") is None:
            continue
        y = base_y + b["level"] * step
        draw_bracket(ax, b["x1"], b["x2"], y, h, b["stars"], lw=1.4, fs=9, star_on_bracket=True)
        max_y_used = max(max_y_used, y + h)

    ax.set_ylim(ymin, max_y_used + 0.03*yr)

'''
============================= FIRST SUPP INFO 4 PANEL FIG ==============
The colors are close.  Here are the true colors:

Control
Description: Bright sky blue or azure.
RGB: rgb(85, 160, 251)
Hex: #55A0FB
 
Excitatory:
Description: light purple.
RGB: rgb(222, 139, 249)
Hex: # DE8BF9
 
Inhibitory:
Description: light turquoise or mint-green color.
RGB: rgb(65, 240, 174)
Hex: #41f0ae
'''
# ============================================================
# SupFig 2x2: min/median/max boxplots for 4 variables (Prism-ish colors)
# Layout:
#   [ Shoulder X | Elbow X ] sharey
#   [ Shoulder Y | Elbow Y ] sharey
# Treatment order: excite, control, inhib, norm
# Each treatment colored Prism-ish; min/median/max are light/med/dark variants.
# ============================================================
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.colors as mcolors

TREATMENT_ORDER = ["excite", "control", "inhib", "norm"]
STAT_ORDER = ["min", "median", "max"]

# Prism-ish treatment base colors
#TREAT_BASE = {
#    "excite":  "#7E57C2",  # purple
#    "control": "#1E88E5",  # blue
#    "inhib":   "#26A69A",  # teal
 #   "norm":    "#9E9E9E",  # grey
#}
# Prism base colors from george:
TREAT_BASE = {
    "excite":  "#DE8BF9",  # purple
    "control": "#55A0FB",  # blue
    "inhib":   "#41f0ae",  # teal
    "norm":    "#9E9E9E",  # grey
}
TREAT_EDGE = {
    "excite":  "#3E2A75",
    "control": "#0B4F8A",
    "inhib":   "#0F6E72",
    "norm":    "#4A4A4A",
}

def _mix_with_white(hexcolor, amt):
    rgb = np.array(mcolors.to_rgb(hexcolor))
    return mcolors.to_hex(rgb*(1-amt) + np.ones(3)*amt)

def _stat_shades(base_hex):
    # light / mid / dark from the same treatment color
    return {
        "min":    _mix_with_white(base_hex, 0.55),
        "median": _mix_with_white(base_hex, 0.30),
        "max":    _mix_with_white(base_hex, 0.10),
    }

def _prep_panel_long(df_long, coord, treat_order=TREATMENT_ORDER):
    sub = df_long[df_long["coord"] == coord].copy()
    sub["treatment"] = pd.Categorical(sub["treatment"], categories=treat_order, ordered=True)
    sub["stat"] = pd.Categorical(sub["stat"], categories=STAT_ORDER, ordered=True)
    return sub

def plot_grouped_minmedmax_by_treatment(ax, sub, title, ylab="(mm)",
                                       treat_order=TREATMENT_ORDER,
                                       base=TREAT_BASE, edge=TREAT_EDGE,
                                       box_width=0.22, offsets=None,
                                       point_alpha=0.65, point_size=3.2):
    """
    Draw "grouped" boxes: for each treatment, three adjacent boxes (min/median/max)
    using light/med/dark shades of that treatment base color.
    """
    if offsets is None:
        offsets = {"min": -0.25, "median": 0.0, "max": 0.25}

    # Map treatments to x positions 0..K-1
    xmap = {t:i for i,t in enumerate(treat_order)}
    sub = sub.copy()
    sub["xpos"] = sub["treatment"].map(xmap).astype(float) + sub["stat"].map(offsets).astype(float)

    # Draw each stat separately so we control colors by treatment
    for st in STAT_ORDER:
        sst = sub[sub["stat"] == st]

        # For each treatment, draw one box at its shifted xpos
        for t in treat_order:
            s = sst[sst["treatment"] == t]
            if s.empty:
                continue
            face = _stat_shades(base[t])[st]
            ec = edge[t]

            vals = s["value_mm"].to_numpy()
            vals = vals[np.isfinite(vals)]   # <-- drops NaN and inf

            if t == "control":
              print("CONTROL", st, "n=", vals.size)
            # Only draw if there's enough data to define a box robustly
            if vals.size >= 3:
                bp = ax.boxplot(
                    [vals],
                    positions=[xmap[t] + offsets[st]],
                    widths=box_width,
                    patch_artist=True,
                    showfliers=False,
                    manage_ticks=False,
                    medianprops=dict(color="#222222", linewidth=1.6),
                    whiskerprops=dict(color="#222222", linewidth=1.3),
                    capprops=dict(color="#222222", linewidth=1.3),
                    boxprops=dict(facecolor=face, edgecolor=ec, linewidth=2.0),
                )
                # Make absolutely sure face/edge are applied (matplotlib versions differ)
                bp["boxes"][0].set_facecolor(face)
                bp["boxes"][0].set_edgecolor(ec)
                bp["boxes"][0].set_linewidth(2.0)
                bp["boxes"][0].set_zorder(2)

        # Points for this stat (jitter around xpos)
        # Use small horizontal jitter so dots don't stack perfectly
        jitter = (np.random.rand(len(sst)) - 0.5) * (box_width * 0.55)
        ax.scatter(
            sst["xpos"].to_numpy() + jitter,
            sst["value_mm"].to_numpy(),
            s=point_size**2,
            c="#111111",
            alpha=point_alpha,
            linewidths=0,
            zorder=3
        )

    # Axis formatting
    ax.set_title(title, fontsize=11)
    ax.set_ylabel(ylab)
    ax.set_xlabel("")
    ax.set_xticks([xmap[t] for t in treat_order])
    ax.set_xticklabels(treat_order, rotation=45, ha="right")
    # Force x-limits so all 4 treatments are always visible
    ax.set_xlim(-0.6, len(treat_order) - 0.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

def make_supfig_minmedmax_2x2_prismish_grouped(df_long,
                                               outfile="supfig_minmedmax_shoulder_elbow_2x2_prismish_redo.pdf"):
    # Layout you wanted:
    panels = [
        ("shoulder_x", "Shoulder X"),
        ("elbow_x",    "Elbow X"),
        ("shoulder_y", "Shoulder Y"),
        ("elbow_y",    "Elbow Y"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(8,6))
    axes = axes.reshape(2, 2)

    # share y within rows
    axes[0, 1].sharey(axes[0, 0])
    axes[1, 1].sharey(axes[1, 0])

    #for ax, (coord, title) in zip(axes.ravel(), panels):
    #    sub = _prep_panel_long(df_long, coord)
    #    plot_grouped_minmedmax_by_treatment(ax, sub, title=title, ylab="(mm)")
    '''
    for ax, (coord, title) in zip(axes.ravel(), panels):
        sub = _prep_panel_long(df_long, coord)
        plot_grouped_minmedmax_by_treatment(ax, sub, title=title, ylab="(mm)")
        add_prism_brackets_for_panel(ax, sub, stats_result, coord,
                                     treat_order=TREATMENT_ORDER,
                                     offsets={"min": -0.25, "median": 0.0, "max": 0.25},
                                     alpha=0.05,
                                     max_pairs_per_stat=6)
    '''

    # INSIDE the for-loop over panels:
    for ax, (coord, title) in zip(axes.ravel(), panels):
        sub = _prep_panel_long(df_long, coord)
        plot_grouped_minmedmax_by_treatment(ax, sub, title=title, ylab="(mm)")

        # compile + place globally
        brackets = compile_brackets_for_panel(
            stats_result, coord,
            treat_order=TREATMENT_ORDER,
            offsets={"min": -0.25, "median": 0.0, "max": 0.25},
            max_pairs_per_stat=6,
            only_vs_control=False   # flip to True if you want cleaner Prism style
        )
        place_and_draw_brackets(
            ax,
            brackets,
            sub_values=sub["value_mm"].values,
            level_step=0.10,  # <- increase/decrease for more/less vertical spacing between brackets
            h_frac=0.02,
            base_pad=0.04,
            overlap_pad=0.02,
            max_levels=12
        )

    # Legend: stat shading meaning (use teal example)
    ex = _stat_shades(TREAT_BASE["inhib"])
    handles = [plt.Line2D([0],[0], color=ex[s], lw=10) for s in STAT_ORDER]
    fig.legend(
        handles, STAT_ORDER,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.95),  # <--- move legend down
        ncol=3,
        frameon=True,
        fontsize=9,
        title="Parameter"
    )

    fig.suptitle("Per-reach summaries (min / median / max) by treatment", fontsize=13, y=0.98)
    #plt.tight_layout(rect=[0, 0, 1, 0.93])
    plt.tight_layout(rect=[0, 0, 1, 0.92])
    plt.savefig(outfile, dpi=300)
    plt.close(fig)

# ---- run it ----
if "df_all_minmedmax_long_redo" not in globals() or df_all_minmedmax_long_redo is None or len(df_all_minmedmax_long_redo) == 0:
    coords_to_do = ["shoulder_y", "shoulder_x", "elbow_x", "elbow_y"]
    df_all_minmedmax_long_redo = export_and_plot_minmedmax_suite(df_frame_redo, coords_to_do, prefix="redo")

# Compute stats once
coords_for_fig = ["shoulder_x", "elbow_x", "shoulder_y", "elbow_y"]
stats_result = compute_kw_and_posthoc(df_all_minmedmax_long_redo, coords_for_fig,
                                      stats=("min","median","max"),
                                      treat_order=TREATMENT_ORDER,
                                      alpha=0.05)


make_supfig_minmedmax_2x2_prismish_grouped(df_all_minmedmax_long_redo)


# ===================== Make nice tables of stats output =======================================================

# ============================================================
# Export stats tables to polished PDF (ReportLab)
# Table S1: Kruskal–Wallis summary
# Table S2: Significant posthoc comparisons (the ones you plotted as bars)
# ============================================================

import pandas as pd
import numpy as np

def _format_p(p):
    try:
        p = float(p)
    except Exception:
        return str(p)
    if p < 1e-4:
        return "<1e-4"
    return f"{p:.4g}"

def _stars_from_p(p):
    p = float(p)
    if p < 1e-4: return "****"
    if p < 1e-3: return "***"
    if p < 1e-2: return "**"
    if p < 5e-2: return "*"
    return "ns"

def df_to_pdf_table(
    df, pdf_path, title="",
    subtitle="",
    footnote="",
    col_widths=None,
    font_size=8,
    header_font_size=9,
    page_size="LETTER",
    landscape_mode=True
):
    """
    Write a polished PDF table using ReportLab.
    """
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import letter, landscape
    from reportlab.platypus import SimpleDocTemplate, Table, TableStyle, Paragraph, Spacer
    from reportlab.lib.styles import getSampleStyleSheet
    from reportlab.lib.units import inch

    pagesize = landscape(letter) if (page_size.upper() == "LETTER" and landscape_mode) else letter

    doc = SimpleDocTemplate(
        pdf_path,
        pagesize=pagesize,
        leftMargin=0.5*inch,
        rightMargin=0.5*inch,
        topMargin=0.5*inch,
        bottomMargin=0.5*inch
    )

    styles = getSampleStyleSheet()
    story = []

    if title:
        story.append(Paragraph(f"<b>{title}</b>", styles["Title"]))
        story.append(Spacer(1, 0.15*inch))
    if subtitle:
        story.append(Paragraph(subtitle, styles["Normal"]))
        story.append(Spacer(1, 0.10*inch))

    # Convert df to string table (keep NaNs empty)
    df_disp = df.copy()
    df_disp = df_disp.replace({np.nan: ""})
    data = [list(df_disp.columns)] + df_disp.astype(str).values.tolist()

    t = Table(data, colWidths=col_widths, repeatRows=1)

    t.setStyle(TableStyle([
        ("FONTNAME", (0,0), (-1,0), "Helvetica-Bold"),
        ("FONTSIZE", (0,0), (-1,0), header_font_size),
        ("TEXTCOLOR", (0,0), (-1,0), colors.white),
        ("BACKGROUND", (0,0), (-1,0), colors.black),

        ("FONTNAME", (0,1), (-1,-1), "Helvetica"),
        ("FONTSIZE", (0,1), (-1,-1), font_size),

        ("ALIGN", (0,0), (-1,-1), "CENTER"),
        ("VALIGN", (0,0), (-1,-1), "MIDDLE"),

        ("GRID", (0,0), (-1,-1), 0.25, colors.grey),

        ("ROWBACKGROUNDS", (0,1), (-1,-1), [colors.whitesmoke, colors.lightgrey]),
        ("LEFTPADDING", (0,0), (-1,-1), 4),
        ("RIGHTPADDING", (0,0), (-1,-1), 4),
        ("TOPPADDING", (0,0), (-1,-1), 3),
        ("BOTTOMPADDING", (0,0), (-1,-1), 3),
    ]))

    story.append(t)

    if footnote:
        story.append(Spacer(1, 0.15*inch))
        story.append(Paragraph(footnote, styles["Normal"]))

    doc.build(story)


# ----------------------------
# TABLE S1: Kruskal–Wallis summary (from existing CSV)
# ----------------------------

def make_table_S1_kw(csv_path="nonparametric_stats_summary.csv",
                     pdf_path="table_S1_nonparametric_kw.pdf"):
    df = pd.read_csv(csv_path)

    # Add N summary per coord/stat
    Ns = (
        df_all_minmedmax_long_redo
        .groupby(["coord", "stat", "treatment"])
        .size()
        .unstack("treatment")
        .fillna(0)
        .astype(int)
    )

    def _fmt_N(row):
        return f'{row.get("excite",0)} / {row.get("control",0)} / {row.get("inhib",0)} / {row.get("norm",0)}'

    df["N (E/C/I/N)"] = [
        _fmt_N(Ns.loc[(r.coord, r.stat)]) for r in df.itertuples()
    ]

    # tidy columns + formatting
    df = df[["coord", "stat", "N (E/C/I/N)", "H", "p_kw"]]
    df["H"] = df["H"].map(lambda x: f"{float(x):.3f}")
    df["p_kw"] = df["p_kw"].map(_format_p)

    # optional: sort nicely
    coord_order = ["shoulder_x","elbow_x","shoulder_y","elbow_y"]
    stat_order = ["min","median","max"]
    df["coord"] = pd.Categorical(df["coord"], categories=coord_order, ordered=True)
    df["stat"] = pd.Categorical(df["stat"], categories=stat_order, ordered=True)
    df = df.sort_values(["coord","stat"]).reset_index(drop=True)

    df_to_pdf_table(
        df,
        pdf_path,
        title="Table S1. Kruskal–Wallis tests across treatments",
        subtitle="Nonparametric omnibus tests run separately for each coordinate and summary statistic (min/median/max).",
        footnote="H: Kruskal–Wallis test statistic. p_kw: uncorrected p-value.",
        font_size=8,
        header_font_size=9,
        landscape_mode=True
    )


# ----------------------------
# TABLE S2: Significant posthoc comparisons (of the ones we plotted)
# ----------------------------

def make_table_S2_posthoc_bars(stats_result,
                               coords=("shoulder_x","elbow_x","shoulder_y","elbow_y"),
                               treat_order=("excite","control","inhib","norm"),
                               max_pairs_per_stat=6,
                               only_vs_control=False,
                               pdf_path="table_S2_multiples.pdf"):
    """
    stats_result should be output of compute_kw_and_posthoc(...).
    We include ONLY reject=True pairs, and only those that would be selected
    by the same bar selection policy (max_pairs_per_stat / only_vs_control).
    """

    rows = []
    for coord in coords:
        for st in ("min","median","max"):
            key = (coord, st)
            if key not in stats_result:
                continue
            pairs = [p for p in stats_result[key]["pairs"] if p.get("reject", False)]
            if only_vs_control:
                pairs = [p for p in pairs if ("control" in (p["a"], p["b"]))]

            # match bar selection policy: strongest first, keep N
            pairs = sorted(pairs, key=lambda d: d["p_adj"])[:max_pairs_per_stat]

            for p in pairs:
                a, b = p["a"], p["b"]

                # get Ns directly from the original dataframe
                sub = df_all_minmedmax_long_redo.query(
                    "coord == @coord and stat == @st"
                )

                Na = sub.loc[sub["treatment"] == a, "value_mm"].dropna().shape[0]
                Nb = sub.loc[sub["treatment"] == b, "value_mm"].dropna().shape[0]

                rows.append({
                    "coord": coord,
                    "stat": st,
                    "comparison": f"{a} vs {b}",
                    "N_A": Na,
                    "N_B": Nb,
                    "p_raw": _format_p(p["p_raw"]),
                    "p_adj": _format_p(p["p_adj"]),
                    "sig": _stars_from_p(p["p_adj"]),
                })


    df = pd.DataFrame(rows)
    if df.empty:
        # still write an empty-but-valid table
        df = df[["coord", "stat", "comparison", "N_A", "N_B", "p_raw", "p_adj", "sig"]]

    coord_order = list(coords)
    df["coord"] = pd.Categorical(df["coord"], categories=coord_order, ordered=True)
    df["stat"] = pd.Categorical(df["stat"], categories=["min","median","max"], ordered=True)
    df = df.sort_values(["coord","stat","p_adj"]).reset_index(drop=True)

    df_to_pdf_table(
        df,
        pdf_path,
        title="Table S2. Significant post hoc pairwise comparisons",
        subtitle=("Pairwise Mann–Whitney U tests (Holm-corrected) reported only for comparisons "
                  "displayed as brackets in the supplementary figure."),
        footnote="p_adj: Holm-corrected p-value. sig: significance code.",
        font_size=8,
        header_font_size=9,
        landscape_mode=True
    )


# ----------------------------
# RUN TABLE EXPORTS
# ----------------------------

# Table S1 from the CSV we generated
make_table_S1_kw()

# Table S2 requires the posthoc 'stats_result' dict to exist in the namespace.
make_table_S2_posthoc_bars(stats_result, max_pairs_per_stat=6, only_vs_control=False)


## =============================================== SUP FIGURE S2: Delta shoulder wrist time series with SPM 
## individual + meansd

# ============================================================
# SUPP FIG S2: Δ(wrist–shoulder) time series, 4 panels + SPM + stats export
# Layout:
#   [ mean±SD ΔX | individuals ΔX ]
#   [ mean±SD ΔY | individuals ΔY ]
# Uses George/Prism treatment colors, SPM bars on mean panels, writes stats txt.
# ============================================================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.patheffects as pe


# ---- Prism base colors from George ----
TREATMENT_ORDER = ["excite", "control", "inhib", "norm"]
TREAT_BASE = {
    "excite":  "#DE8BF9",  # purple
    "control": "#55A0FB",  # blue
    "inhib":   "#41f0ae",  # teal
    "norm":    "#9E9E9E",  # grey
}

# ------------------------------------------------------------
# 1) Build Δ(wrist–shoulder) dataframe (frame-level)
# ------------------------------------------------------------

def build_delta_wrist_minus_shoulder(df, id_col="reach_id", time_col="time", group_col="treatment",
                                    wrist=("wrist_x","wrist_y"),
                                    shoulder=("shoulder_x","shoulder_y")):
    """
    Returns df with columns: reach_id, time, treatment, deltax_ws, deltay_ws.
    Δ is wrist - shoulder (consistent with earlier "wrist-shoulder relative deltas").
    """
    req = [id_col, time_col, group_col, wrist[0], wrist[1], shoulder[0], shoulder[1]]
    missing = [c for c in req if c not in df.columns]
    if missing:
        raise KeyError(f"Missing columns for delta computation: {missing}")

    out = df[[id_col, time_col, group_col, wrist[0], wrist[1], shoulder[0], shoulder[1]]].copy()
    out["deltax_ws"] = out[wrist[0]] - out[shoulder[0]]
    out["deltay_ws"] = out[wrist[1]] - out[shoulder[1]]
    return out


# ------------------------------------------------------------
# 2) SPM pairwise tests (spm1d)
# ------------------------------------------------------------

def run_spm_pairwise_equalvar(df, value_col, group_col="treatment", time_col="time", id_col="reach_id", alpha=0.05):
    """
    Pairwise SPM t-tests across groups. Uses equal_var=True (works for your data).
    Returns list of dicts with clusters containing index endpoints and p-values.
    """
    import spm1d

    groups = [g for g in TREATMENT_ORDER if g in df[group_col].unique()]
    time_axis = np.sort(df[time_col].unique())

    results = []
    for i in range(len(groups)):
        for j in range(i+1, len(groups)):
            g1, g2 = groups[i], groups[j]

            A = (df[df[group_col] == g1]
                 .pivot_table(index=id_col, columns=time_col, values=value_col, aggfunc="mean")
                 .reindex(columns=time_axis)
                 .to_numpy())
            B = (df[df[group_col] == g2]
                 .pivot_table(index=id_col, columns=time_col, values=value_col, aggfunc="mean")
                 .reindex(columns=time_axis)
                 .to_numpy())

            # drop rows with any NaN (SPM hates them)
            A = A[~np.isnan(A).any(axis=1)]
            B = B[~np.isnan(B).any(axis=1)]

            if A.shape[0] < 2 or B.shape[0] < 2:
                # too few reaches for SPM
                results.append(dict(pair=f"{g1}_vs_{g2}", n1=A.shape[0], n2=B.shape[0], clusters=[]))
                continue

            ttest = spm1d.stats.ttest2(A, B, equal_var=True)
            ti = ttest.inference(alpha=alpha, two_tailed=True)

            clusters = []
            for cl in ti.clusters:
                clusters.append(dict(
                    p=float(cl.p),
                    start=int(cl.endpoints[0]),
                    end=int(cl.endpoints[1]),
                ))

            results.append(dict(pair=f"{g1}_vs_{g2}", n1=A.shape[0], n2=B.shape[0], clusters=clusters))

    return results, time_axis


# ------------------------------------------------------------
# 3) SPM bars helper (draw at bottom of axis)
# ------------------------------------------------------------
def add_spm_bars(ax, spm_results, time_axis, y_frac=0.06, gap_frac=0.04,
                fontsize=7, color="#111111", alpha=1.0, lw=3.0):
    """
    Draws simple solid black significance line segments near bottom of axis.
    Each pair gets its own 'lane' (y position).
    """
    ymin, ymax = ax.get_ylim()
    yr = ymax - ymin if ymax > ymin else 1.0

    y0 = ymin + y_frac * yr
    lane_gap = gap_frac * yr

    abbrev = {"excite":"E", "control":"C", "inhib":"I", "norm":"N"}

    lane = 0
    for res in spm_results:
        clusters = [c for c in res["clusters"] if c["p"] < 0.05]
        if not clusters:
            continue

        g1, g2 = res["pair"].split("_vs_")
        label = f"{abbrev.get(g1,g1[0].upper())}-{abbrev.get(g2,g2[0].upper())}"

        y = y0 + lane * lane_gap

        # label at left
        ax.text(
            time_axis[0], y, label,
            ha="left", va="center",
            fontsize=fontsize,
            color=color,
            alpha=alpha,
            path_effects=[
                pe.Stroke(linewidth=3.0, foreground="white"),
                pe.Normal()
            ]
        )

        for cl in clusters:
            s_idx, e_idx = int(cl["start"]), int(cl["end"])
            s_idx = max(0, min(s_idx, len(time_axis)-1))
            e_idx = max(0, min(e_idx, len(time_axis)-1))
            t1 = float(time_axis[s_idx])
            t2 = float(time_axis[e_idx])
            ax.hlines(y, t1, t2, colors=color, linewidth=lw, alpha=alpha)

        lane += 1

def export_spm_stats_txt(path, spm_x, spm_y, time_axis):
    """
    Writes a simple human-readable SPM summary.
    """
    def _fmt(res_list, name):
        lines = [f"=== {name} ==="]
        for res in res_list:
            pair = res["pair"]
            lines.append(f"\n{pair} (n1={res.get('n1','?')}, n2={res.get('n2','?')})")
            sig = [c for c in res["clusters"] if c["p"] < 0.05]
            if not sig:
                lines.append("  no significant clusters (p<0.05)")
                continue
            for c in sig:
                t1 = time_axis[c["start"]]
                t2 = time_axis[c["end"]]
                lines.append(f"  p={c['p']:.4g}, idx=({c['start']},{c['end']}), time=({t1:.4g},{t2:.4g})")
        lines.append("\n")
        return "\n".join(lines)

    txt = _fmt(spm_x, "ΔX (wrist–shoulder)") + _fmt(spm_y, "ΔY (wrist–shoulder)")
    with open(path, "w") as f:
        f.write(txt)


# ------------------------------------------------------------
# 4) Plotting: 4 panels (mean±SD left, individuals right)
# ------------------------------------------------------------

def _lineplot_mean_sd(ax, df, ycol, title):
    # seaborn API changed: ci="sd" -> errorbar="sd" in newer versions
    try:
        sns.lineplot(data=df, x="time", y=ycol, hue="treatment",
                     hue_order=TREATMENT_ORDER, palette=TREAT_BASE,
                     errorbar="sd", ax=ax)
    except TypeError:
        sns.lineplot(data=df, x="time", y=ycol, hue="treatment",
                     hue_order=TREATMENT_ORDER, palette=TREAT_BASE,
                     ci="sd", ax=ax)
    ax.set_title(title, fontsize=11)
    ax.set_xlabel("time (s)")
    ax.set_ylabel("(mm)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

def _lineplot_individuals(ax, df, ycol, title):
    # draw each reach separately, colored by treatment
    sns.lineplot(data=df, x="time", y=ycol,
                 hue="treatment", hue_order=TREATMENT_ORDER, palette=TREAT_BASE,
                 units="reach_id", estimator=None, alpha=0.35, linewidth=1.0, ax=ax)
    ax.set_title(title, fontsize=11)
    ax.set_xlabel("time (s)")
    ax.set_ylabel("(mm)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

def make_supfig_S2_delta_ws(df_delta,
                            outfile="supfig_S2_delta_wrist_shoulder_spm.pdf",
                            spm_txt_out="spm_delta_ws_stats.txt"):
    # SPM
    spm_x, time_axis = run_spm_pairwise_equalvar(df_delta, value_col="deltax_ws")
    spm_y, _ = run_spm_pairwise_equalvar(df_delta, value_col="deltay_ws")

    export_spm_stats_txt(spm_txt_out, spm_x, spm_y, time_axis)

    fig, axes = plt.subplots(2, 2, figsize=(9, 6), sharex=True)
    # layout: X top, Y bottom; mean left, indiv right
    ax_mx, ax_ix = axes[0,0], axes[0,1]
    ax_my, ax_iy = axes[1,0], axes[1,1]

    _lineplot_mean_sd(ax_mx, df_delta, "deltax_ws", "ΔX wrist–shoulder (mean ± SD)")
    _lineplot_individuals(ax_ix, df_delta, "deltax_ws", "ΔX wrist–shoulder (individual reaches)")

    _lineplot_mean_sd(ax_my, df_delta, "deltay_ws", "ΔY wrist–shoulder (mean ± SD)")
    _lineplot_individuals(ax_iy, df_delta, "deltay_ws", "ΔY wrist–shoulder (individual reaches)")

    # add SPM bars to mean panels only
    add_spm_bars(ax_mx, spm_x, time_axis, y_frac=0.06)
    add_spm_bars(ax_my, spm_y, time_axis, y_frac=0.06)

    # single legend (use mean X axis legend)
    handles, labels = ax_mx.get_legend_handles_labels()
    ax_mx.legend_.remove()
    ax_ix.legend_.remove()
    ax_my.legend_.remove()
    ax_iy.legend_.remove()
    fig.suptitle("Δ(wrist–shoulder) time series by treatment with SPM", fontsize=13, y=0.985)

    fig.legend(
        handles, labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.955),  # << move legend down below suptitle
        ncol=4, frameon=True, fontsize=9
    )

    plt.tight_layout(rect=[0, 0, 1, 0.915])
    plt.savefig(outfile, dpi=300)
    plt.close(fig)

    return spm_x, spm_y


# ------------------------------------------------------------
# RUN
# ------------------------------------------------------------

# choose your source dataframe here:
DF_SOURCE = df_frame_redo  # <- change if your frame-level df has another name

df_delta_ws = build_delta_wrist_minus_shoulder(DF_SOURCE)
df_delta_ws.to_csv("alldata_delta_ws_redo.csv", index=False)

spm_dx_ws, spm_dy_ws = make_supfig_S2_delta_ws(
    df_delta_ws,
    outfile="supfig_S2_delta_ws_4panel_spm.pdf",
    spm_txt_out="spm_delta_ws_stats.txt"
)

#==============================## Nicely formatted pdf table for spm results as well as text:

def spm_results_to_df(spm_results, time_axis, measure_name):
    rows = []
    for res in spm_results:
        pair = res["pair"].replace("_vs_", " vs ")
        n1 = res.get("n1", "")
        n2 = res.get("n2", "")
        for cl in res["clusters"]:
            if cl["p"] >= 0.05:
                continue
            s_idx = int(cl["start"])
            e_idx = int(cl["end"])
            s_idx = max(0, min(s_idx, len(time_axis)-1))
            e_idx = max(0, min(e_idx, len(time_axis)-1))
            t1 = float(time_axis[s_idx])
            t2 = float(time_axis[e_idx])
            rows.append(dict(
                measure=measure_name,
                comparison=pair,
                n1=n1,
                n2=n2,
                p=f"{cl['p']:.4g}",
                t_start=f"{t1:.4g}",
                t_end=f"{t2:.4g}",
                duration=f"{(t2 - t1):.4g}",
            ))
    df = pd.DataFrame(rows)
    if df.empty:
        df = pd.DataFrame(columns=["measure","comparison","n1","n2","p","t_start","t_end","duration"])
    return df

def df_to_pdf_table_reportlab(df, pdf_path, title, subtitle="", footnote="",
                              landscape_mode=True, font_size=8):
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import letter, landscape
    from reportlab.platypus import SimpleDocTemplate, Table, TableStyle, Paragraph, Spacer
    from reportlab.lib.styles import getSampleStyleSheet
    from reportlab.lib.units import inch

    pagesize = landscape(letter) if landscape_mode else letter
    doc = SimpleDocTemplate(pdf_path, pagesize=pagesize,
                            leftMargin=0.5*inch, rightMargin=0.5*inch,
                            topMargin=0.5*inch, bottomMargin=0.5*inch)

    styles = getSampleStyleSheet()
    story = []

    story.append(Paragraph(f"<b>{title}</b>", styles["Title"]))
    if subtitle:
        story.append(Spacer(1, 0.08*inch))
        story.append(Paragraph(subtitle, styles["Normal"]))
    story.append(Spacer(1, 0.15*inch))

    dff = df.copy().replace({np.nan: ""}).astype(str)
    data = [list(dff.columns)] + dff.values.tolist()

    table = Table(data, repeatRows=1)

    table.setStyle(TableStyle([
        ("FONTNAME", (0,0), (-1,0), "Helvetica-Bold"),
        ("FONTSIZE", (0,0), (-1,0), font_size+1),
        ("TEXTCOLOR", (0,0), (-1,0), colors.white),
        ("BACKGROUND", (0,0), (-1,0), colors.black),

        ("FONTNAME", (0,1), (-1,-1), "Helvetica"),
        ("FONTSIZE", (0,1), (-1,-1), font_size),

        ("ALIGN", (0,0), (-1,-1), "CENTER"),
        ("VALIGN", (0,0), (-1,-1), "MIDDLE"),

        ("GRID", (0,0), (-1,-1), 0.25, colors.grey),
        ("ROWBACKGROUNDS", (0,1), (-1,-1), [colors.whitesmoke, colors.lightgrey]),
        ("LEFTPADDING", (0,0), (-1,-1), 4),
        ("RIGHTPADDING", (0,0), (-1,-1), 4),
        ("TOPPADDING", (0,0), (-1,-1), 3),
        ("BOTTOMPADDING", (0,0), (-1,-1), 3),
    ]))

    story.append(table)

    if footnote:
        story.append(Spacer(1, 0.15*inch))
        story.append(Paragraph(footnote, styles["Normal"]))

    doc.build(story)

time_axis = np.sort(df_delta_ws["time"].unique())
df_spm_x = spm_results_to_df(spm_dx_ws, time_axis, "ΔX wrist–shoulder")
df_spm_y = spm_results_to_df(spm_dy_ws, time_axis, "ΔY wrist–shoulder")
df_s3 = pd.concat([df_spm_x, df_spm_y], ignore_index=True)

df_s3 = df_s3.sort_values(["measure", "p"]).reset_index(drop=True)
df_s3.to_csv("table_S3_spm_delta_ws.csv", index=False)

df_to_pdf_table_reportlab(
    df_s3,
    pdf_path="table_S3_spm_delta_ws.pdf",
    title="Table S3. Significant SPM clusters for Δ(wrist–shoulder) time series",
    subtitle="Clusters reflect time regions where pairwise SPM t-tests detected significant differences between treatments (p < 0.05, two-tailed).",
    footnote="n1/n2 denote number of reaches in each group used for the SPM test; duration = t_end − t_start."
)


# ======== 2026-04-29 =============== Adding individual X and Y eblow shoulder mean=_SD graphs

# ============================================================
# SUPP FIGS: Raw shoulder/elbow X/Y time series + SPM bars
# Style matched to supfig_S2_delta_ws_4panel_spm.pdf
# ============================================================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.patheffects as pe

TREATMENT_ORDER = ["excite", "control", "inhib", "norm"]

TREAT_BASE = {
    "excite":  "#DE8BF9",
    "control": "#55A0FB",
    "inhib":   "#41f0ae",
    "norm":    "#9E9E9E",
}

# ------------------------------------------------------------
# SPM pairwise tests
# ------------------------------------------------------------

def run_spm_pairwise_equalvar_raw(df, value_col,
                                  group_col="treatment",
                                  time_col="time",
                                  id_col="reach_id",
                                  alpha=0.05):
    """
    Pairwise SPM t-tests across treatments for one time-series variable.
    Uses equal_var=True, matching prior working SPM setup.
    """
    import spm1d

    groups = [g for g in TREATMENT_ORDER if g in df[group_col].unique()]
    time_axis = np.sort(df[time_col].unique())

    results = []

    for i in range(len(groups)):
        for j in range(i + 1, len(groups)):
            g1, g2 = groups[i], groups[j]

            A = (
                df[df[group_col] == g1]
                .pivot_table(index=id_col, columns=time_col, values=value_col, aggfunc="mean")
                .reindex(columns=time_axis)
                .to_numpy()
            )

            B = (
                df[df[group_col] == g2]
                .pivot_table(index=id_col, columns=time_col, values=value_col, aggfunc="mean")
                .reindex(columns=time_axis)
                .to_numpy()
            )

            A = A[~np.isnan(A).any(axis=1)]
            B = B[~np.isnan(B).any(axis=1)]

            if A.shape[0] < 2 or B.shape[0] < 2:
                results.append(dict(pair=f"{g1}_vs_{g2}", n1=A.shape[0], n2=B.shape[0], clusters=[]))
                continue

            ttest = spm1d.stats.ttest2(A, B, equal_var=True)
            ti = ttest.inference(alpha=alpha, two_tailed=True)

            clusters = []
            for cl in ti.clusters:
                clusters.append(dict(
                    p=float(cl.p),
                    start=int(cl.endpoints[0]),
                    end=int(cl.endpoints[1]),
                ))

            results.append(dict(pair=f"{g1}_vs_{g2}", n1=A.shape[0], n2=B.shape[0], clusters=clusters))

    return results, time_axis


# ------------------------------------------------------------
# SPM bars: simple black lines near bottom, with white-halo labels
# ------------------------------------------------------------

def add_spm_bars_simple(ax, spm_results, time_axis,
                        y_frac=0.06,
                        gap_frac=0.04,
                        fontsize=7,
                        color="#111111",
                        lw=2.4):
    """
    Draws simple solid SPM significance bars near bottom of axis.
    Labels get white halo so they remain visible over black lines.
    """
    ymin, ymax = ax.get_ylim()
    yr = ymax - ymin if ymax > ymin else 1.0

    y0 = ymin + y_frac * yr
    lane_gap = gap_frac * yr

    abbrev = {"excite": "E", "control": "C", "inhib": "I", "norm": "N"}

    lane = 0
    for res in spm_results:
        clusters = [c for c in res["clusters"] if c["p"] < 0.05]
        if not clusters:
            continue

        g1, g2 = res["pair"].split("_vs_")
        label = f"{abbrev.get(g1, g1[0].upper())}-{abbrev.get(g2, g2[0].upper())}"

        y = y0 + lane * lane_gap

        ax.text(
            time_axis[0], y, label,
            ha="left", va="center",
            fontsize=fontsize,
            color=color,
            path_effects=[
                pe.Stroke(linewidth=3.0, foreground="white"),
                pe.Normal()
            ],
            zorder=10
        )

        for cl in clusters:
            s_idx = max(0, min(int(cl["start"]), len(time_axis) - 1))
            e_idx = max(0, min(int(cl["end"]), len(time_axis) - 1))

            t1 = float(time_axis[s_idx])
            t2 = float(time_axis[e_idx])

            ax.hlines(y, t1, t2, colors=color, linewidth=lw, zorder=9)

        lane += 1


# ------------------------------------------------------------
# Export SPM stats text
# ------------------------------------------------------------

def export_spm_stats_txt_raw(path, spm_dict, time_axis_dict):
    """
    spm_dict: dict of {variable_label: spm_results}
    time_axis_dict: dict of {variable_label: time_axis}
    """
    lines = []

    for label, spm_results in spm_dict.items():
        time_axis = time_axis_dict[label]
        lines.append(f"=== {label} ===")

        for res in spm_results:
            pair = res["pair"]
            lines.append(f"\n{pair} (n1={res.get('n1','?')}, n2={res.get('n2','?')})")

            sig = [c for c in res["clusters"] if c["p"] < 0.05]
            if not sig:
                lines.append("  no significant clusters (p < 0.05)")
                continue

            for c in sig:
                t1 = time_axis[int(c["start"])]
                t2 = time_axis[int(c["end"])]
                lines.append(
                    f"  p={c['p']:.4g}, "
                    f"idx=({c['start']},{c['end']}), "
                    f"time=({t1:.4g},{t2:.4g})"
                )

        lines.append("\n")

    with open(path, "w") as f:
        f.write("\n".join(lines))


# ------------------------------------------------------------
# Plot helpers
# ------------------------------------------------------------

def _mean_sd_panel(ax, df, ycol, title, ylabel="(mm)"):
    try:
        sns.lineplot(
            data=df,
            x="time", y=ycol,
            hue="treatment",
            hue_order=TREATMENT_ORDER,
            palette=TREAT_BASE,
            errorbar="sd",
            ax=ax
        )
    except TypeError:
        sns.lineplot(
            data=df,
            x="time", y=ycol,
            hue="treatment",
            hue_order=TREATMENT_ORDER,
            palette=TREAT_BASE,
            ci="sd",
            ax=ax
        )

    ax.set_title(title, fontsize=11)
    ax.set_xlabel("time (s)")
    ax.set_ylabel(ylabel)
    ax.axhline(0, color="black", linewidth=0.8, alpha=0.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def _individual_panel(ax, df, ycol, title, ylabel="(mm)", alpha=0.28):
    sns.lineplot(
        data=df,
        x="time", y=ycol,
        hue="treatment",
        hue_order=TREATMENT_ORDER,
        palette=TREAT_BASE,
        units="reach_id",
        estimator=None,
        alpha=alpha,
        linewidth=1.0,
        ax=ax
    )

    ax.set_title(title, fontsize=11)
    ax.set_xlabel("time (s)")
    ax.set_ylabel(ylabel)
    ax.axhline(0, color="black", linewidth=0.8, alpha=0.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def _collect_legend_and_remove(fig, axes):
    handles, labels = axes[0].get_legend_handles_labels()

    for ax in axes:
        leg = ax.get_legend()
        if leg is not None:
            leg.remove()

    fig.legend(
        handles, labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.955),
        ncol=4,
        frameon=True,
        fontsize=9
    )


# ------------------------------------------------------------
# Full 4-panel version:
#   [ mean±SD X | individual X ]
#   [ mean±SD Y | individual Y ]
# ------------------------------------------------------------

def make_raw_xy_4panel_spm(df,
                           marker="shoulder",
                           outfile=None,
                           stats_txt_out=None,
                           include_individuals=True):
    """
    marker: 'shoulder' or 'elbow'
    Makes 4-panel figure if include_individuals=True.
    If include_individuals=False, makes 2-panel mean±SD only figure.
    """

    xcol = f"{marker}_x"
    ycol = f"{marker}_y"

    missing = [c for c in ["reach_id", "time", "treatment", xcol, ycol] if c not in df.columns]
    if missing:
        raise KeyError(f"Missing columns for {marker}: {missing}")

    if outfile is None:
        outfile = f"supfig_raw_{marker}_xy_4panel_spm.pdf" if include_individuals else f"supfig_raw_{marker}_xy_meansd_spm.pdf"

    if stats_txt_out is None:
        stats_txt_out = f"spm_raw_{marker}_xy_stats.txt"

    # Run SPM
    spm_x, time_x = run_spm_pairwise_equalvar_raw(df, xcol)
    spm_y, time_y = run_spm_pairwise_equalvar_raw(df, ycol)

    export_spm_stats_txt_raw(
        stats_txt_out,
        spm_dict={
            f"{marker.upper()} X": spm_x,
            f"{marker.upper()} Y": spm_y,
        },
        time_axis_dict={
            f"{marker.upper()} X": time_x,
            f"{marker.upper()} Y": time_y,
        }
    )

    if include_individuals:
        fig, axes = plt.subplots(2, 2, figsize=(9, 6), sharex=True)
        ax_mx, ax_ix = axes[0, 0], axes[0, 1]
        ax_my, ax_iy = axes[1, 0], axes[1, 1]

        _mean_sd_panel(ax_mx, df, xcol, f"{marker.capitalize()} X (mean ± SD)")
        _individual_panel(ax_ix, df, xcol, f"{marker.capitalize()} X (individual reaches)")

        _mean_sd_panel(ax_my, df, ycol, f"{marker.capitalize()} Y (mean ± SD)")
        _individual_panel(ax_iy, df, ycol, f"{marker.capitalize()} Y (individual reaches)")

        add_spm_bars_simple(ax_mx, spm_x, time_x, y_frac=0.06)
        add_spm_bars_simple(ax_my, spm_y, time_y, y_frac=0.06)

        _collect_legend_and_remove(fig, [ax_mx, ax_ix, ax_my, ax_iy])

        fig.suptitle(f"{marker.capitalize()} raw coordinate time series by treatment with SPM",
                     fontsize=13, y=0.985)
        plt.tight_layout(rect=[0, 0, 1, 0.915])

    else:
        fig, axes = plt.subplots(2, 1, figsize=(6.5, 6), sharex=True)
        ax_mx, ax_my = axes[0], axes[1]

        _mean_sd_panel(ax_mx, df, xcol, f"{marker.capitalize()} X (mean ± SD)")
        _mean_sd_panel(ax_my, df, ycol, f"{marker.capitalize()} Y (mean ± SD)")

        add_spm_bars_simple(ax_mx, spm_x, time_x, y_frac=0.06)
        add_spm_bars_simple(ax_my, spm_y, time_y, y_frac=0.06)

        _collect_legend_and_remove(fig, [ax_mx, ax_my])

        fig.suptitle(f"{marker.capitalize()} raw coordinate trajectories by treatment with SPM",
                     fontsize=13, y=0.985)
        plt.tight_layout(rect=[0, 0, 1, 0.915])

    plt.savefig(outfile, dpi=300)
    plt.close(fig)

    return {
        "spm_x": spm_x,
        "spm_y": spm_y,
        "time_x": time_x,
        "time_y": time_y,
        "outfile": outfile,
        "stats_txt": stats_txt_out,
    }


# ------------------------------------------------------------
# RUN: full four-panel versions
# ------------------------------------------------------------

# above we wrote this, looks to be latest;
#df_frame_redo3.to_csv("alldata_markers_xy_redo_plus_deltas_angle_dist2pellet.csv", index=False)
df_apr26 = pd.read_csv("alldata_markers_xy_redo_plus_deltas_angle_dist2pellet.csv")

DF_SOURCE = df_apr26  # change if your final frame-level df has another name

# THIS ONE GOOD USING AS IS.
shoulder_raw_spm = make_raw_xy_4panel_spm(
    DF_SOURCE,
    marker="shoulder",
    outfile="supfig_raw_shoulder_xy_4panel_spm.pdf",
    stats_txt_out="spm_raw_shoulder_xy_stats.txt",
    include_individuals=True
)
# THE INHIB TRACKING WAS TOO JUMPY - TRYING FOR FILTER BELOW.
elbow_raw_spm = make_raw_xy_4panel_spm(
    DF_SOURCE,
    marker="elbow",
    outfile="supfig_raw_elbow_xy_4panel_spm.pdf",
    stats_txt_out="spm_raw_elbow_xy_stats.txt",
    include_individuals=True
)

# ------------------------------------------------------------
# OPTIONAL: mean±SD only versions, cleaner if individual panels are too messy
# ------------------------------------------------------------
# NOT USED SO FAR.
shoulder_raw_spm_means_only = make_raw_xy_4panel_spm(
    DF_SOURCE,
    marker="shoulder",
    outfile="supfig_raw_shoulder_xy_meansd_spm.pdf",
    stats_txt_out="spm_raw_shoulder_xy_stats_meansdonly.txt",
    include_individuals=False
)

elbow_raw_spm_means_only = make_raw_xy_4panel_spm(
    DF_SOURCE,
    marker="elbow",
    outfile="supfig_raw_elbow_xy_meansd_spm.pdf",
    stats_txt_out="spm_raw_elbow_xy_stats_meansdonly.txt",
    include_individuals=False
)

# ============================================================
# Heavy low-pass smoothing for inhibitory elbow traces only
# These had longer marker occlusions but solid trajectories
# either side of the occlusion so filling will work.
# ============================================================

from scipy.signal import butter, filtfilt
import numpy as np
import pandas as pd

def lowpass_inhibitory_elbow_only(
    df,
    cols=("elbow_x", "elbow_y"),
    treatment_col="treatment",
    target_treatment="inhib",
    reach_col="reach_id",
    time_col="time",
    cutoff_hz=6.0,     # heavy-ish smoothing; try 4.0 if still jumpy
    fs_hz=250.0,       # 200 samples over ~0.8s = ~250 Hz
    order=3
):
    """
    Returns a copy of df where only inhibitory elbow_x/y traces are low-pass filtered
    reach-by-reach. Other treatments and markers are unchanged.
    """
    out = df.copy()

    nyq = 0.5 * fs_hz
    Wn = cutoff_hz / nyq
    b, a = butter(order, Wn, btype="low")

    mask = out[treatment_col].astype(str).str.lower() == target_treatment.lower()

    for rid, idx in out.loc[mask].groupby(reach_col).groups.items():
        idx = list(idx)
        # keep original time order
        idx = out.loc[idx].sort_values(time_col).index

        for col in cols:
            y = out.loc[idx, col].astype(float).to_numpy()

            if np.sum(np.isfinite(y)) < max(12, order * 4):
                continue

            # fill tiny NaN gaps before filtering
            ys = pd.Series(y).interpolate().bfill().ffill().to_numpy()

            # filtfilt can fail if trace too short
            padlen = min(3 * max(len(a), len(b)), len(ys) - 1)
            if padlen <= 0:
                continue

            out.loc[idx, col] = filtfilt(b, a, ys, padlen=padlen)

    return out


# Make smoothed copy for elbow figure only
df_frame_redo_elbow_inhib_lp = lowpass_inhibitory_elbow_only(
    DF_SOURCE,
    cols=("elbow_x", "elbow_y"),
    cutoff_hz=6.0,
    fs_hz=250.0
)
# save it
df_frame_redo_elbow_inhib_lp.to_csv(
    "alldata_markers_xy_redo_elbow_inhib_lowpass.csv",
    index=False
)

# make new plot:
elbow_raw_spm_lp = make_raw_xy_4panel_spm(
    df_frame_redo_elbow_inhib_lp,
    marker="elbow",
    outfile="supfig_raw_elbow_xy_4panel_spm_inhib_lowpass.pdf",
    stats_txt_out="spm_raw_elbow_xy_stats_inhib_lowpass.txt",
    include_individuals=True
)

## ================ That looks good - clearly linking deterministically
# the same feature across the gap without un-physical jumps. Verified
# against the videos. Pretty tables:

# ============================================================
# TABLE S4: SPM results for low-pass inhibitory elbow raw X/Y
# ============================================================

def spm_results_to_df(spm_results, time_axis, measure_name):
    rows = []
    for res in spm_results:
        pair = res["pair"].replace("_vs_", " vs ")
        n1 = res.get("n1", "")
        n2 = res.get("n2", "")

        for cl in res["clusters"]:
            if cl["p"] >= 0.05:
                continue

            s_idx = int(cl["start"])
            e_idx = int(cl["end"])
            s_idx = max(0, min(s_idx, len(time_axis) - 1))
            e_idx = max(0, min(e_idx, len(time_axis) - 1))

            t1 = float(time_axis[s_idx])
            t2 = float(time_axis[e_idx])

            rows.append({
                "measure": measure_name,
                "comparison": pair,
                "n1": n1,
                "n2": n2,
                "p": f"{cl['p']:.4g}",
                "t_start": f"{t1:.4g}",
                "t_end": f"{t2:.4g}",
                "duration": f"{(t2 - t1):.4g}",
            })

    df = pd.DataFrame(rows)
    if df.empty:
        df = pd.DataFrame(
            columns=["measure", "comparison", "n1", "n2", "p", "t_start", "t_end", "duration"]
        )
    return df


# Build tidy table from low-pass elbow SPM results
df_elbow_lp_smp_x = spm_results_to_df(
    elbow_raw_spm_lp["spm_x"],
    elbow_raw_spm_lp["time_x"],
    "Elbow X"
)

df_elbow_lp_smp_y = spm_results_to_df(
    elbow_raw_spm_lp["spm_y"],
    elbow_raw_spm_lp["time_y"],
    "Elbow Y"
)

df_table_S4_elbow_lp_spm = pd.concat(
    [df_elbow_lp_smp_x, df_elbow_lp_smp_y],
    ignore_index=True
)

df_table_S4_elbow_lp_spm = df_table_S4_elbow_lp_spm.sort_values(
    ["measure", "p"]
).reset_index(drop=True)

df_table_S4_elbow_lp_spm.to_csv(
    "table_S4_elbow_lowpass_spm.csv",
    index=False
)


# Pretty PDF table using ReportLab
df_to_pdf_table_reportlab(
    df_table_S4_elbow_lp_spm,
    pdf_path="table_S4_elbow_lowpass_spm.pdf",
    title="Table S4. Significant SPM clusters for elbow raw coordinate trajectories",
    subtitle=(
        "Pairwise statistical parametric mapping analyses of elbow X and Y trajectories. "
        "Inhibitory elbow trajectories were low-pass filtered before plotting and SPM analysis."
    ),
    footnote=(
        "Only significant clusters are shown (p < 0.05, two-tailed). "
        "n1/n2 denote the number of reaches in each group used for the SPM test; "
        "duration = t_end − t_start."
    )
)


## SWweet! not table S5
# ============================================================
# TABLE S5: SPM results for shoulder raw X/Y
# ============================================================

df_shoulder_spm_x = spm_results_to_df(
    shoulder_raw_spm["spm_x"],
    shoulder_raw_spm["time_x"],
    "Shoulder X"
)

df_shoulder_spm_y = spm_results_to_df(
    shoulder_raw_spm["spm_y"],
    shoulder_raw_spm["time_y"],
    "Shoulder Y"
)

df_table_S5_shoulder_spm = pd.concat(
    [df_shoulder_spm_x, df_shoulder_spm_y],
    ignore_index=True
)

df_table_S5_shoulder_spm = df_table_S5_shoulder_spm.sort_values(
    ["measure", "p"]
).reset_index(drop=True)

df_table_S5_shoulder_spm.to_csv(
    "table_S5_shoulder_spm.csv",
    index=False
)

df_to_pdf_table_reportlab(
    df_table_S5_shoulder_spm,
    pdf_path="table_S5_shoulder_spm.pdf",
    title="Table S5. Significant SPM clusters for shoulder raw coordinate trajectories",
    subtitle=(
        "Pairwise statistical parametric mapping analyses of shoulder X and Y trajectories."
    ),
    footnote=(
        "Only significant clusters are shown (p < 0.05, two-tailed). "
        "n1/n2 denote the number of reaches in each group used for the SPM test; "
        "duration = t_end − t_start."
    )
)

# S2b - all comparisons.
# ============================================================
# TABLE S2b: All post hoc pairwise comparisons, not only significant
# ============================================================

def make_table_S2b_all_posthoc(stats_result,
                               coords=("shoulder_x", "elbow_x", "shoulder_y", "elbow_y"),
                               pdf_path="table_S2b_all_posthoc_comparisons.pdf",
                               csv_path="table_S2b_all_posthoc_comparisons.csv"):
    """
    Exports all post hoc pairwise comparisons from stats_result,
    including non-significant comparisons.
    """

    rows = []

    for coord in coords:
        for st in ("min", "median", "max"):
            key = (coord, st)
            if key not in stats_result:
                continue

            kw_p = stats_result[key].get("kw_p", np.nan)
            pairs = stats_result[key].get("pairs", [])

            for p in pairs:
                a, b = p["a"], p["b"]

                sub = df_all_minmedmax_long_redo.query(
                    "coord == @coord and stat == @st"
                )

                Na = sub.loc[sub["treatment"] == a, "value_mm"].dropna().shape[0]
                Nb = sub.loc[sub["treatment"] == b, "value_mm"].dropna().shape[0]

                rows.append({
                    "coord": coord,
                    "stat": st,
                    "comparison": f"{a} vs {b}",
                    "N_A": Na,
                    "N_B": Nb,
                    "KW_p": _format_p(kw_p),
                    "p_raw": _format_p(p["p_raw"]),
                    "p_adj": _format_p(p["p_adj"]),
                    "sig": _stars_from_p(p["p_adj"]),
                })

    df = pd.DataFrame(rows)

    if df.empty:
        df = pd.DataFrame(columns=[
            "coord", "stat", "comparison", "N_A", "N_B",
            "KW_p", "p_raw", "p_adj", "sig"
        ])

    coord_order = list(coords)
    stat_order = ["min", "median", "max"]

    df["coord"] = pd.Categorical(df["coord"], categories=coord_order, ordered=True)
    df["stat"] = pd.Categorical(df["stat"], categories=stat_order, ordered=True)

    # Optional: put excitatory vs control near top within each coord/stat
    comparison_order = [
        "excite vs control",
        "excite vs inhib",
        "excite vs norm",
        "control vs inhib",
        "control vs norm",
        "inhib vs norm",
    ]
    df["comparison"] = pd.Categorical(
        df["comparison"],
        categories=comparison_order,
        ordered=True
    )

    df = df.sort_values(["coord", "stat", "comparison"]).reset_index(drop=True)

    # Convert categoricals back to strings for clean export
    df["coord"] = df["coord"].astype(str)
    df["stat"] = df["stat"].astype(str)
    df["comparison"] = df["comparison"].astype(str)

    df.to_csv(csv_path, index=False)

    df_to_pdf_table_reportlab(
        df,
        pdf_path=pdf_path,
        title="Table S2b. All post hoc pairwise comparisons for extremal kinematic measures",
        subtitle=(
            "Pairwise Mann–Whitney U tests for all treatment comparisons following "
            "Kruskal–Wallis omnibus tests of extremal shoulder and elbow kinematics."
        ),
        footnote=(
            "N_A and N_B denote the number of reaches in each comparison group. "
            "p_raw indicates the uncorrected pairwise Mann–Whitney U p-value; "
            "p_adj indicates the Holm-corrected p-value. KW_p indicates the corresponding "
            "Kruskal–Wallis omnibus p-value for that coordinate and summary statistic."
        )
    )

    return df


# ---- run it ----
df_table_S2b_all_posthoc = make_table_S2b_all_posthoc(
    stats_result,
    coords=("shoulder_x", "elbow_x", "shoulder_y", "elbow_y"),
    pdf_path="table_S2b_all_posthoc_comparisons.pdf",
    csv_path="table_S2b_all_posthoc_comparisons.csv"
)
