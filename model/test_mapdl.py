# -*- coding: utf-8 -*-
"""
Created on Fri Dec 11 16:58:14 2026

@author: Lenovo
"""

from ansys.mapdl.core import launch_mapdl

print("Starting MAPDL ... (can take 1-2 minutes the first time)")
mapdl = launch_mapdl()
print(mapdl)
mapdl.exit()
print("MAPDL closed - everything works!")