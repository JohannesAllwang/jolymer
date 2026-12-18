# -*- coding: utf-8 -*-
"""
Created on Mon Dec 14 13:32:07 2020

@author: xcill
"""

import sys
import jolysec.sas
import jolygmx.sas

from jolysec import *
from jolygmx import *

sys.modules["jolymer.sas"] = jolysec.sas
sys.modules["jolymer.gsas"] = jolygmx.sas
