#!/usr/bin/env python

import click
import sys
import pandas as pd
import seaborn as sns
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# Family size metrics

def fam_metrics2df(file, prefix = 'all'):
    
    data = pd.read_csv(file, sep = '\t')
    
    # Convert relevant columns to numeric, using errors='coerce' to handle non-numeric values
    numeric_columns = ['raw_reads', 'duplicates', 'sscs', 'dscs',
                        'expected_dscs', 'recovery_of_dscs', 'unique_reads', 'uq_reads_duplex',
                        'unique_molecules', 'raw_x_dscs', 'raw_x_sscs', 'sscs_x_dscs',
                        'duplex_raw_reads', 'duplex_sscs', 'duplex_raw_x_dscs',
                        'duplex_raw_x_sscs', 'noduplex_raw_reads', 'noduplex_sscs',
                        'noduplex_raw_x_sscs', 'peak_size']
    
    # Convert the specified columns to numeric
    for col in numeric_columns:
        if col in data.columns:  # Check if column exists before conversion
            data[col] = pd.to_numeric(data[col], errors='coerce')
    
    # transform multiple rows per sample to single row per sample
    pivot_df = data.pivot_table(index=['sample', 'raw_reads', 'sscs', 'raw_x_sscs', 'duplicates'], columns='quality', aggfunc='first')
    pivot_df.columns = [f'{col[1]}.{col[0]}' for col in pivot_df.columns]
    for prune in ["unique_molecules", "unique_reads"]:
        pivot_df[prune] = pivot_df[f"allm.{prune}"].copy()
        pivot_df = pivot_df.drop([f"allm.{prune}", f"duplex.{prune}"], axis = 'columns')
    data = pivot_df.reset_index()
    data.columns = ["sample"] + [f'FamMetrics>>{prefix}.{x}' for x in data.columns[1:] ]
    data["sample"] = data["sample"].astype(str)
    
    return data



def fam_curves2df(file, prefix = 'all'):
    """
    This function reads a TSV file containing family size distribution data curves and reshapes it into a wide format.
    """
    data = pd.read_csv(file, sep = '\t')

    summarized_data = data[['sample', 'quality', 'in_duplex']].copy()
    
    vals = data[[ x for x in list(data.columns) if x not in ['sample', 'quality', 'in_duplex'] ]]
    summarized_data["vector"] = vals.apply(lambda x: x.values, axis = 1)
    
    summarized_data_wide = summarized_data.pivot_table(index=['sample'], columns=['quality', 'in_duplex'], aggfunc='first')
    summarized_data_wide.columns = [f'FamCurves>>{prefix}.{x}.{y}.sscs' for _, x, y in summarized_data_wide.columns]
    summarized_data_wide = summarized_data_wide.reset_index()
    summarized_data_wide[f"FamCurves>>{prefix}.dist.sscs"] = summarized_data_wide[[f"FamCurves>>{prefix}.allm.False.sscs", f"FamCurves>>{prefix}.allm.True.sscs"]].sum(axis = 1)
    summarized_data_wide["sample"] = summarized_data_wide["sample"].astype(str)
    
    return summarized_data_wide

# Family size metrics - off target metrics

def compute_off_targets_metrics(data_family):
    """
    With the information from on target and total reads compute the familymetrics for off targets.
    """
    
    off_target_df = data_family[["sample"]].copy()
    
    for column in ['sscs', 'raw_reads', 'unique_molecules', 'unique_reads']:
        off_target_df[f'FamMetrics>>off_target.{column}'] = data_family[f'FamMetrics>>all.{column}'] - data_family[f'FamMetrics>>on_target.{column}']

    off_target_df['FamMetrics>>off_target.raw_x_sscs'] = off_target_df['FamMetrics>>off_target.raw_reads'] / off_target_df['FamMetrics>>off_target.sscs']

    column = 'dscs'

    for level in ["allm", "duplex"]:
        off_target_df[f'FamMetrics>>off_target.{level}.{column}'] = data_family[f'FamMetrics>>all.{level}.{column}'] - data_family[f'FamMetrics>>on_target.{level}.{column}']

        off_target_df[f'FamMetrics>>off_target.{level}.raw_x_dscs'] = off_target_df[f'FamMetrics>>off_target.raw_reads'] / off_target_df[f'FamMetrics>>off_target.{level}.dscs']
        off_target_df[f'FamMetrics>>off_target.{level}.sscs_x_dscs'] = off_target_df[f'FamMetrics>>off_target.sscs'] / off_target_df[f'FamMetrics>>off_target.{level}.dscs']

    for column in ['dist.sscs',
                'allm.False.sscs',
                'allm.True.sscs',
                'duplex.False.sscs',
                'duplex.True.sscs']:
        
        off_target_df[f'FamCurves>>off_target.{column}'] = data_family[f'FamCurves>>all.{column}'] * data_family[f'FamMetrics>>all.sscs'] \
                                                            - data_family[f'FamCurves>>on_target.{column}'] * data_family[f'FamMetrics>>on_target.sscs']

        off_target_df[f'FamCurves>>off_target.{column}'] = off_target_df[f'FamCurves>>off_target.{column}'] / off_target_df[f'FamMetrics>>off_target.sscs']
        
    return off_target_df    



# Compute FOR OPTIMAL metrics
def compute_desired_sequencing_metrics(family_data,
                                    desired_amplification = 18):
    """
    Here we are computing the metrics that are used for estimating the optimal sequencing.
    """
    
    family_data['FamMetrics>>on_target.unique_molecules_perc'] = family_data['FamMetrics>>on_target.unique_molecules'] / family_data['FamMetrics>>all.unique_molecules']
    family_data['FamMetrics>>off_target.unique_molecules_perc'] = family_data['FamMetrics>>off_target.unique_molecules'] / family_data['FamMetrics>>all.unique_molecules']
    
    family_data['FamMetrics>>amplification_bias.on/off'] = ( family_data['FamMetrics>>on_target.raw_reads'] / family_data['FamMetrics>>on_target.unique_molecules'] ) \
                                                                / ( family_data['FamMetrics>>off_target.raw_reads'] / family_data['FamMetrics>>off_target.unique_molecules'] )


    #UM * %on * desired_amplification = reads for optimal on target
    #UM * %off * (desired_amplification / amplification_bias.on/off )  = reads for optimal off target

    family_data['FamMetrics>>molecules_for_optimal_on_target'] = family_data['FamMetrics>>on_target.unique_molecules'] * \
                                                                desired_amplification
    
    family_data['FamMetrics>>molecules_for_optimal_off_target'] = family_data['FamMetrics>>off_target.unique_molecules'] * \
                                                                ( desired_amplification / family_data['FamMetrics>>amplification_bias.on/off'])
    
    family_data['FamMetrics>>total_molecules_for_optimal'] = family_data['FamMetrics>>molecules_for_optimal_on_target'] + family_data['FamMetrics>>molecules_for_optimal_off_target']
    family_data['FamMetrics>>total_GBs_for_optimal'] = family_data['FamMetrics>>total_molecules_for_optimal'] * 300 / 1000000000

    family_data["FamMetrics>>on_target.duplex_conversion_rate"] = family_data['FamMetrics>>molecules_for_optimal_on_target'] / family_data['FamMetrics>>on_target.duplex.dscs']
    family_data["FamMetrics>>off_target.duplex_conversion_rate"] = family_data['FamMetrics>>molecules_for_optimal_off_target'] / family_data['FamMetrics>>off_target.duplex.dscs']
    family_data["FamMetrics>>all.duplex_conversion_rate"] = family_data['FamMetrics>>total_molecules_for_optimal'] / family_data['FamMetrics>>all.duplex.dscs']

    family_data['FamMetrics>>all.GBs'] = family_data['FamMetrics>>all.raw_reads'] * 300 / 1000000000
    family_data['FamMetrics>>missing_GBs_for_optimal'] = family_data['FamMetrics>>total_GBs_for_optimal'] - family_data['FamMetrics>>all.GBs']
    family_data['FamMetrics>>missing_GBs_for_optimal'] = family_data['FamMetrics>>missing_GBs_for_optimal'].apply(lambda x: 0 if x < 0 else x)

    family_data['FamMetrics>>missing_raw_reads_for_optimal'] = family_data['FamMetrics>>total_molecules_for_optimal'] - family_data['FamMetrics>>all.raw_reads']
    family_data['FamMetrics>>missing_raw_reads_for_optimal'] = family_data['FamMetrics>>missing_raw_reads_for_optimal'].apply(lambda x: 0 if x < 0 else x)

    return family_data


# Compute metrics from family metrics

def compute_metrics_from_familymetrics(on_target_file, all_file, on_target_curve_file, all_curve_file):
    data_met = fam_metrics2df(all_file)
    data_met_ont = fam_metrics2df(on_target_file, prefix ='on_target')

    data_curv = fam_curves2df(all_curve_file)
    data_curv_ont = fam_curves2df(on_target_curve_file, prefix = 'on_target')

    data = data_met.merge(data_curv, on='sample')
    data_ont = data_met_ont.merge(data_curv_ont, on='sample')
    
    data_family = data.merge(data_ont, on='sample')
    
    # print(data_family.columns.tolist())

    off_targets_families = compute_off_targets_metrics(data_family)
    data_family_joined = data_family.merge(off_targets_families, on='sample')
    
    return compute_desired_sequencing_metrics(data_family_joined)


# Off target curves

def off_target_curves2long(data_family, sample, quality = 'allm'):
    """
    Reshape the off target family size curves of a single sample into a long
    dataframe with the columns family_size, in_duplex and fraction_reads.
    """

    rows = []
    for in_duplex in [False, True]:
        column = f'FamCurves>>off_target.{quality}.{in_duplex}.sscs'
        if column not in data_family.columns:
            continue
        values = np.asarray(data_family.loc[data_family['sample'] == sample, column].values[0], dtype = float)
        for family_size, fraction_reads in enumerate(values, start = 1):
            rows.append({'family_size': family_size,
                         'in_duplex': in_duplex,
                         'fraction_reads': fraction_reads})

    return pd.DataFrame(rows, columns = ['family_size', 'in_duplex', 'fraction_reads'])


def plot_off_target_curves(data_family, limx = (0, 50)):
    """
    Plot the off target family size curves of every sample, one PDF per sample,
    in the same style as the on target family size plots.
    """

    for sample in data_family['sample'].unique():

        data_curve = off_target_curves2long(data_family, sample)
        if data_curve.empty:
            continue

        try:
            peak_size = data_curve[data_curve['in_duplex']]['family_size'].values[
                np.argmax(data_curve[data_curve['in_duplex']]['fraction_reads'].values)]
        except (ValueError, IndexError):
            peak_size = 0

        fig, ax1 = plt.subplots(1, 1, figsize = (8, 6))
        sns.lineplot(data = data_curve,
                     x = "family_size",
                     y = "fraction_reads",
                     hue = "in_duplex",
                     marker = 'o',
                     palette = {True: "k", False: "r"},
                     ax = ax1)

        ax1.axvline(x = peak_size, color = "blue", linestyle = "--", label = f"Peak:{peak_size}")
        ax1.set_xlim(limx)
        ax1.set_xlabel("Family size")
        ax1.set_ylabel("Fraction of reads")
        ax1.legend(title = "in duplex\nfamilies")
        fig.suptitle(f"{sample} off target")
        fig.savefig(f"{sample}.off_target.pdf", bbox_inches = 'tight')
        plt.close(fig)

    return 0


def off_target_curves2df(data_family):
    """
    Build a table with the off target family size curves in the same wide format
    used for the on target curves (one row per sample, quality and in_duplex).
    """

    curves = []
    for sample in data_family['sample'].unique():
        for quality in ['allm', 'duplex']:
            data_curve = off_target_curves2long(data_family, sample, quality = quality)
            if data_curve.empty:
                continue
            pivot_df = data_curve.pivot_table(index = 'in_duplex', columns = 'family_size',
                                              values = 'fraction_reads', fill_value = 0)
            pivot_df = pivot_df.reindex(sorted(pivot_df.columns), axis = 1)
            for in_duplex in [False, True]:
                if in_duplex not in pivot_df.index:
                    continue
                row = {'sample': sample, 'quality': quality, 'in_duplex': in_duplex}
                row.update({int(k): v for k, v in pivot_df.loc[in_duplex].items()})
                curves.append(row)

    if not curves:
        return pd.DataFrame()

    return pd.DataFrame(curves)


def optimal_sequencing2df(data_family):
    """
    Build the cohort table summarizing the optimal sequencing computations.
    """

    columns = {
        'sample'                                                        : 'sample',
        'FamMetrics>>all.raw_reads'                                     : 'raw_reads',
        'FamMetrics>>all.GBs'                                           : 'current_GBs',
        'FamMetrics>>missing_raw_reads_for_optimal'                     : 'missing_raw_reads_for_optimal',
        'FamMetrics>>missing_GBs_for_optimal'                           : 'missing_GBs_for_optimal',

        'FamMetrics>>all.unique_molecules'                              : 'all_unique_molecules',
        'FamMetrics>>total_GBs_for_optimal'                             : 'total_GBs_for_optimal',

        'FamMetrics>>all.duplex_conversion_rate'                        : 'all_duplex_conversion_rate',

        # 'FamMetrics>>on_target.unique_molecules'                        : 'on_target_unique_molecules',
        # 'FamMetrics>>off_target.unique_molecules'                       : 'off_target_unique_molecules',
        'FamMetrics>>on_target.unique_molecules_perc'                   : 'on_target_unique_molecules_perc',
        # 'FamMetrics>>off_target.unique_molecules_perc'                  : 'off_target_unique_molecules_perc',
        'FamMetrics>>amplification_bias.on/off'                         : 'amplification_bias_on_off',
        # 'FamMetrics>>molecules_for_optimal_on_target'                   : 'molecules_for_optimal_on_target',
        # 'FamMetrics>>molecules_for_optimal_off_target'                  : 'molecules_for_optimal_off_target',
        # 'FamMetrics>>total_molecules_for_optimal'                       : 'total_molecules_for_optimal',
        # 'FamMetrics>>on_target.duplex_conversion_rate'                  : 'on_target_duplex_conversion_rate',
        # 'FamMetrics>>off_target.duplex_conversion_rate'                 : 'off_target_duplex_conversion_rate',
    }

    available = {source: target for source, target in columns.items() if source in data_family.columns}

    return data_family[list(available.keys())].rename(columns = available)



@click.command()
@click.option('--on_target_metrics', '-t', required=True, type=click.Path(exists=True), help='Path to the on-target metrics file.')
@click.option('--all_metrics', '-a', required=True, type=click.Path(exists=True), help='Path to the all metrics file.')
@click.option('--on_target_curve', '-c', required=True, type=click.Path(exists=True), help='Path to the on-target curve file.')
@click.option('--all_curve', '-C', required=True, type=click.Path(exists=True), help='Path to the all curve file.')
@click.option('--output-prefix', '-p', required=True, type=click.Path(), help='Prefix for the output files.')
def main(on_target_metrics, all_metrics, on_target_curve, all_curve, output_prefix):
    """
    Main function to process the input file(s) and generate plots.
    Accepts one or more input files for aggregation.
    """

    # Convert tuple to list, or handle single file
    data_family_complete = compute_metrics_from_familymetrics(on_target_metrics, all_metrics, on_target_curve, all_curve)
    
    # off target family size curves, one PDF per sample plus the curve table
    plot_off_target_curves(data_family_complete)

    off_target_curves = off_target_curves2df(data_family_complete)
    if not off_target_curves.empty:
        off_target_curves.to_csv("curves_summary.tsv", sep='\t', index=False)

    # cohort table summarizing the optimal sequencing computations
    optimal_sequencing2df(data_family_complete).to_csv(output_prefix + ".optimal_sequencing.tsv", sep='\t', index=False)

if __name__ == '__main__':
    main()
