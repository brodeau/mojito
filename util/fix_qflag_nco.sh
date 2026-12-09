#!/usr/bin/env bash
#
# Writes a copy of an RGPS netCDF file (made by `SaveRGPStoNC()` of mojito, or by Anton's converter)
# in which `q_flag` is stored as UNSIGNED bytes (`ubyte`, 0-255), as in the original Kwok `.mat` files.
#
# Why: `q_flag` is `uint8` (0-255) in the `.mat` files, but it was written as a SIGNED `byte` (-128..127),
# so all values above 127 wrapped around to negative values (v -> v-256). No information was lost:
# reading the same bytes as unsigned gives back the exact original values (checked against the `.mat`).
#
# Usage: ./fix_qflag_nco.sh <input.nc(4)> <output.nc4>
#
# The output is netCDF-4 (compressed). The input file is never modified.

set -e

if [ $# -ne 2 ]; then
    echo "Usage: ${0} <input.nc(4)> <output.nc4>"; exit 1
fi
fin="${1}"
fout="${2}"

# Refuse to overwrite an existing file, and refuse to work in place:
if [ ! -f "${fin}" ];  then echo "ERROR: input file ${fin} not found!"; exit 1; fi
if [ -e "${fout}" ];   then echo "ERROR: output file ${fout} already exists, remove it first!"; exit 1; fi

# Nothing to do if `q_flag` is not in the file:
if ! ncks -m -v q_flag "${fin}" >/dev/null 2>&1; then
    echo "ERROR: no variable \`q_flag\` in ${fin}!"; exit 1
fi

# Temporary file in the same folder as the output, removed at the end (also on error):
ftmp="${fout}.tmp_$$"
trap 'rm -f "${ftmp}"' EXIT

# 1/ Build the unsigned flag `q_flag_u`: go through a `short` (RAM-only variable `*zq`, not written) so that
#    negative values can be put back to their original value (+256) before converting to `ubyte`.
#    Output in netCDF-4 format (-4), compressed (-L 5):
ncap2 -O -4 -L 5 -s '*zq=short(q_flag); where(zq<0s) zq=zq+256s; q_flag_u=ubyte(zq);' "${fin}" "${ftmp}"

# 2/ Remove the old signed `q_flag` (all other variables and attributes are copied as they are):
ncks -O -4 -L 5 -x -v q_flag "${ftmp}" "${fout}"

# 3/ Give the new variable the name `q_flag` again, with its attribute, plus a note of what was done:
ncrename -O -v q_flag_u,q_flag "${fout}"
ncatted -O -h -a long_name,q_flag,o,c,"Quality flag of virtual buoy" \
              -a comment,q_flag,o,c,"Stored as unsigned byte (0-255) as in the original Kwok .mat files (was wrongly stored as signed byte before)" \
              "${fout}"

# 4/ Show the new type of `q_flag` (must be `ubyte`):
echo " *** ${fout} written."
ncks -m -v q_flag "${fout}" | grep -i "q_flag"
