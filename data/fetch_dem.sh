#!/bin/bash
# Copernicus DEM GLO-30 tiles used in the study (public AWS bucket). Copies are already in dem/.
mkdir -p dem; cd dem
for t in N51_00_W009_00 N52_00_W008_00 N52_00_W009_00 N53_00_W007_00 N53_00_W009_00 N53_00_W010_00; do
  n=Copernicus_DSM_COG_10_${t}_DEM
  [ -f $n.tif ] || curl -sSfO https://copernicus-dem-30m.s3.amazonaws.com/$n/$n.tif
done
