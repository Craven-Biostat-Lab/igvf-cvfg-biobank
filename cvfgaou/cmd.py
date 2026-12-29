"""CLI that don't require optional packages"""

from argparse import ArgumentParser
from cvfgaou.aou import collect_participant_covariates
from cvfgaou.odds import estimate_logOR
import pandas as pd
import os

def collect_aou_covariates(args=None):
    if args is None:
        parser = ArgumentParser(
            description="Collect covariates of interest for all AoU participants."
        )
        parser.add_argument('out')
        parser.add_argument('--dataset', default=os.environ.get("WORKSPACE_CDR"))
        parser.add_argument('--ancestry-table', default='gs://fc-aou-datasets-controlled/v8/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv')
        parser.add_argument('--use-bq', action='store_true', default='BIGQUERY_STORAGE_API_ENABLED' in os.environ)

        args = parser.parse_args()

    collect_participant_covariates(args.dataset, args.ancestry_table, args.use_bq).to_parquet(args.out)


def estimate_odds_ratios(args=None):

    if args is None:
        parser = ArgumentParser(
            description="Estimates odds ratios using LR"
        )
        parser.add_argument('--cohort', required=True)
        parser.add_argument('--covariates', required=True)
        parser.add_argument('--carriers', required=True)
        parser.add_argument('--odds-ratios', required=True)

        args = parser.parse_args()
    
    # Open input frames
    carriers_df = pd.read_parquet(args.carriers)

    # Grab cohort, join to covariates
    # Loop through carriers columns, join to dataframe
    # Compute ORs (each carrier column becomes an OR row)
    # Build ouptut table

    df = pd.read_parquet(args.cohort).merge(
        pd.read_parquet(args.covariates),
        left_index=True,
        right_index=True
    )

    pd.DataFrame.from_dict(
        {
            col:
                estimate_logOR(
                    carriers_df[carriers_df[col]].index.to_series,
                    df
                )
            for col in carriers_df.columns
        },
        orient='index'
    ).to_parquet(args.odds_ratios)