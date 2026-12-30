FROM python:3.12

RUN pip install \
    "git+https://github.com/Craven-Biostat-Lab/igvf-cvfg-biobank.git@cromwell"