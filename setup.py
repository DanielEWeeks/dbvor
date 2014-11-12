#
#   dbVOR: The Vor Genetic Database System
#   Copyright (C) 2011-2014 Robert Baron, Daniel E. Weeks, and the
#   University of Pittsburgh
#
#   This file is part of the dbVOR package, which is free software; you
#   can redistribute it and/or modify it under the terms of the GNU
#   General Public License as published by the Free Software Foundation;
#   either version 3 of the License, or (at your option) any later
#   version.
#
#   dbVOR is distributed in the hope that it will be useful, but WITHOUT
#   ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
#   FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
#   for more details.
#
#   You should have received a copy of the GNU General Public License along
#   with this program; if not, write to the Free Software Foundation, Inc.,
#   51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
#
#   For further information contact:
#       Robert Baron
#       e-mail: rvb5@pitt.edu
#       or
#       Daniel E. Weeks
#       e-mail: weeks@pitt.edu
#
# ===========================================================================

#
# recipes
# pip install setuptools
# pip install wheel

# python setup.py bdist_egg
# python setup.py bdist_wheel

# pip install --no-index -f "dist" dbVOR
# pip uninstall dbVOR

# ls -l /Library/Python/2.7/site-packages

from setuptools import setup
#from setuptools.dist import Distribution
import sys

if sys.version_info < (3,):
    cvt = {}
else:
    cvt = {
#   'test_suite':        [],

#   'use_2to3'               : True,
#   'convert_2to3_doctests'  : [],
#   'use 2to3_fixers'        : [],
#   'use 2to3_exclude_fixers': [],
}

setup(
    name             = 'dbVOR',
    version          = '0.95',
#   description      = '',
#   long-description = '',

    author           = 'rvb5',
    author_email     = 'rvb5@pitt.edu',
    maintainer       = 'weeks',
    maintainer_email = 'weeks@pitt.edu',
    package_dir      = {'' : '.'},
    packages         = ['dbVORlib', 'dbVORlib.select', 'dbVORlib.table'],

#   url              = '',
#   license          = '',

#   classifiers      = [],
#   keywords         = [],

#   requires         = [],


    **cvt
)

