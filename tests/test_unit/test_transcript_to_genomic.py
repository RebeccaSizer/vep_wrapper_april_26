import pytest
from unittest.mock import patch, MagicMock

from modules.transcript_to_genomic import hgvs_vv, genomic_to_vcf

@pytest.fixture
def make_list():
    def make_list():
      
        variants = ["NM_001009944.2:c.965C>T", "NM_001009944.2:c.386G>T", 
                "NM_001009944.3:c.2968_2969delinsCT", "NM_000296.3:c.1910C>T"]
            
        return variants 

    return make_list()


@pytest.fixture
def make_vv_response():
    make_vv_response():
    
