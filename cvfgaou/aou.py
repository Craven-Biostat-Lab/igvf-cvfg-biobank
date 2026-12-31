"""Utilities specific to how All of Us does things"""

import ast
from functools import cache
import pandas as pd
from pandas_gbq import read_gbq


def collect_participant_covariates(dataset, ancestry_table, use_bq=True):
    """Collect covariates of interest for all AoU participants.
    
    Gets demographics, ancestry PCA, and event counts for all participants with WGS data.
    """

    # Demographics and event count table for all WGS participants

    count_events_sql = f"""
        SELECT *
        FROM (
            SELECT
                person_id,
                COUNT(DISTINCT condition_start_date) AS n_events,
                MIN(condition_start_date) AS first_event,
                MAX(condition_start_date) AS last_event
            FROM `{dataset}.condition_occurrence`
            WHERE
                person_id IN (
                    SELECT person_id FROM `{dataset}.cb_search_person`
                    WHERE has_whole_genome_variant = 1
                )
            GROUP BY person_id
        ) INNER JOIN (
            SELECT
                person_id,
                sex_at_birth,
                dob,
                age_at_cdr
            FROM `{dataset}.cb_search_person`
        ) USING (person_id)
    """

    count_events_df = read_gbq(
        count_events_sql,
        index_col='person_id',
        dialect='standard',
        use_bqstorage_api=use_bq
    ).assign(
        first_event = lambda df: pd.to_datetime(df.first_event),
        last_event = lambda df: pd.to_datetime(df.last_event),
        dob = lambda df: pd.to_datetime(df.dob)
    )

    # Quick fix to be able to access local and cloud locations.
    # TODO: Add a proper check for the kind of path we get
    try:
        ancestry_df = pd.read_table(ancestry_table)
    except:
        ancestry_df = pd.read_table(
            ancestry_table,
            storage_options={'requester_pays': True}
        )

    pca_df = pd.concat(
        [
            ancestry_df[['research_id']],
            ancestry_df.pca_features.apply(
                lambda x: pd.Series(ast.literal_eval(x))
            ).rename(
                columns=lambda c: f'pca_{c}'
            )
        ],
        axis='columns'
    )

    result_df = count_events_df.merge(
        pca_df,
        left_index=True,
        right_on='research_id' 
    )

    return result_df


class CohortLoader():

    def __init__(
        self,
        gene_cohort_map,
        ancestry_df,
        demo_df,
        data_dir
    ):
        self.gene_cohort_map = gene_cohort_map
        self.ancestry_df = ancestry_df
        self.demo_df = demo_df
        self.data_dir = data_dir
        self.trichotomize_age = True
    

    @cache
    def gene_cohort(self, gene):

        case_dfs = [
            pd.read_table(
                f'{self.data_dir}/{case_cohort}',
                usecols=['person_id'],
                index_col='person_id'
            ).assign(case=1)
            for case_cohort in self.gene_cohort_map[gene][0]
        ]

        controls = None
        for control_cohort in self.gene_cohort_map[gene][1]:
            df = pd.read_table(f'{self.data_dir}/{control_cohort}',
                usecols=['person_id'],
                index_col='person_id'
            )
            if controls is None:
                controls = df
            else:
                controls = controls.join(df, how='inner')
        
        result = pd.concat(
            case_dfs + [controls.assign(case=0)]
        ).join(self.ancestry_df).join(self.demo_df)
        
        if self.trichotomize_age:
            result.sex_at_birth.where(
                result.sex_at_birth.isin(['Male', 'Female']),
                'Other',
                inplace=True
            )
        
        return result
