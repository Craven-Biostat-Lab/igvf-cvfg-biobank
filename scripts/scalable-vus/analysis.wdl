version 1.0

task collect_participant_covariates {
    # Maybe should be direct query to AoU tables?
    input {
        File package_wheel # Temnporary workaround for pip install from our repo
        File ancestry_pca = 'gs://fc-aou-datasets-controlled/v8/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv'
        String dataset
        Boolean use_bq = true
    }

    command <<<
        set -e

        pip install --no-index ~{package_wheel}
        collect-aou-covariates covariates.parquet --dataset ~{dataset} --ancestry-table ~{ancestry_pca} ~{if use_bq then "--use-bq" else ""}
    >>>

    output {
        File covariates = "covariates.parquet"
    }

    runtime {
        docker: "python:3.14"
    }
}

task identify_carrier_groups {
    input {
        File variant_groups
    }

    command <<<
        pip install git+https://github.com/Craven-Biostat-Lab/igvf-cvfg-biobank.git@cromwell[hail]
        identify-carrier-groups --variants ~{variant_groups} --carriers carrier_groups.parquet
    >>>

    output {
        File carrier_groups = "carrier_groups.parquet"
    }

    runtime {
        docker: "hailgenetics/hail:0.2.140-py3.14"
    }
}

task estimate_odds_ratios {
    input {
        File case_control_cohort
        File covariates
        File carrier_groups
    }

    command <<<
        python estimate-odds-ratios \
            --cohort ~{case_control_cohort} \
            --covariates ~{covariates} \
            --carriers ~{carrier_groups} \
            --odds-ratios odds_ratio_df.parquet
    >>>

    output {
        File odds_ratio_df = "odds_ratio_df.parquet"
    }
}

workflow single_dataset_analysis {
    input {
        File package_wheel
        String dataset
        File ancestry_pca
        File case_control_cohort
        File variant_groups
    }

    call collect_participant_covariates {
        input:
            package_wheel = package_wheel,
            dataset = dataset,
            ancestry_pca = ancestry_pca
    }

    call identify_carrier_groups {
        input:
            variant_groups = variant_groups
    }

    call estimate_odds_ratios {
        input:
            case_control_cohort = case_control_cohort,
            covariates = collect_participant_covariates.covariates,
            carrier_groups = identify_carrier_groups.carrier_groups
    }

    output {
        File odds_ratio_estimates = estimate_odds_ratios.odds_ratio_df
    }
}

#workflow all_datasets_analysis {
#    input {}

    # Case-control pool generation per gene goes here
    
    #call collect_participant_covariates {}

    # Carrier definition functional
    # OR calculation functional
    # Detailed variant statistics functional
    # Survival curves funcitonal
    
    # -//- ExCALIBR

    # -//- Combined points
    
    # Annnotate VEPs
    
    # -//- VEPs
    
    # OR postprocessing

#    output {}
#}