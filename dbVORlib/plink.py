#
# ===========================================================================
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

import os, os.path
import struct
import time
import pdb

from   gwas     import GWAS
from   snp      import Snp
from   util     import printnl, log, gzopen, zipopen, input_dir

class Plink(GWAS):

    def __init__(self, db):
        super(Plink, self).__init__(db)
        self._ordered_markers = []
        self._ordered_members = []
        self._ordered_samples = []

    def add_options(self, config):
        super(Plink, self).add_options(config)

        config.add_option("--plinkmap", action="store", type="string",
                          help="file for Plink map file")
        config.add_option("--plinkped", action="store", type="string",
                          help="file for Plink ped file")
        config.add_option("--plinksample", action="store", type="string",
                          help="file for sample file")
        config.add_option("--plinkbed", action="store", type="string",
                          help="file for Plink bed file")


    def make_snps(self, dbi, options):
        if options.plinkmap is None:
            raise Exception("No PLINK Map specified.")
        FILE = input_dir(options, options.plinkmap)
        if not os.path.isfile(FILE):
            raise Exception("For \"{0}\", cannot find PLINK Map:\n\"{1}\"".format(options.config, FILE))
        self.read_snps(dbi, FILE, options)

    def marker_file(self, FILE, dbi, snp_exclude, options):
        Otime = time.time()

        self._Uchr = self.chrm2int('U')

        printnl("PLINK map file: {0}".format(options.plinkmap))
        if FILE.endswith('zip'):
            File = zipopen(FILE)
        else:
            File = gzopen(FILE)

        Line = 0
#       csv.register_dialect('o_sep', delimiter=options.sep, quoting=csv.QUOTE_NONE)
#       for line in csv.reader(File, 'o_sep'):
        for line in File:
            line = line.strip().split(options.sep)
            Line += 1
            if line[0] == '':             continue
            if line[0].startswith('#'):   continue

            if options.debug:
                printnl("Line {0}:{1}".format(Line, line))
            self._snp_count += 1

            chrm, snp, gm, bp, a, b = line

            rs = snp
            if snp in snp_exclude:
                continue

            rs = self.do_probeid_remap(snp, rs, options)
            rs = self.do_rs_remap(rs, options)

            gm = float(gm)

            self.define_snp(snp, rs, chrm, bp, gm, a+b, Line, options)
        File.close()

        self.sort(options)
#       log.pop("reading mapping")

        _ordered_markers = []
        _ordered_samples = []
        _ordered_members = []
    def member_marker(self, options):
        AuxMFILE = input_dir(options, options.plinkmap)
        MFile = gzopen(AuxMFILE)
        Line = 0
#r
        for line in MFile:
#           line = line.strip().split(options.sep)
            line = line.strip()
            Line += 1
            if line[0] == '':             continue
            if line[0].startswith('#'):   continue
#           (chrm, rs) = line[:2]
            (chrm, rs, rest) = line.split(None, 2)
#           self._chr_list
            if rs in self._snp_hash:
                r = self._snp_hash[rs]
            else:
                r = None
            self._ordered_markers.append(r)
        MFile.close()

        AuxSFILE = input_dir(options, options.plinksample)
        SFile = gzopen(AuxSFILE)
        Line = 0
        for line in SFile:
            line = line.strip()
            Line += 1
            if line[0] == '':             continue
            if line[0].startswith('#'):   continue
            (rest, sample) = line.rsplit(None, 1)
            self._ordered_samples.append(sample)
        SFile.close()

        AuxPFILE = input_dir(options, options.plinkped)
        PFile = gzopen(AuxPFILE)
        Line = 0
        for line in PFile:
            line = line.strip()
            Line += 1
            if line[0] == '':             continue
            if line[0].startswith('#'):   continue
            (ped, per, rest) = line.split(None, 2)
            if ped == '0': ped = per
            self._ordered_members.append((ped, per))
        PFile.close()

    def sample_file(self, FILE, options):
        sampled = {}
        import io

        File = io.open(FILE, mode='rb', buffering=0)
        ttime = time.time()
        self.member_marker(options)
        printnl("3 files {0:.3f} sec".format(time.time()-ttime))
        self._process_count += 1
        Line = 0

        BED_HDR = "\x6c\x1b"
        hd = File.read(2)
        if hd != BED_HDR:
            printnl("{0} is not a bed file.  Header is {1}".format(FILE, hd))
        snp_major = File.read(1)
        snp_major = struct.unpack('b', snp_major)[0]
        if snp_major != '0' and snp_major != 1:
            printnl("{0} is not a bed file.  SNP_MAJOR is {1}".format(FILE, snp_major))

        memberl = len(self._ordered_members)
        memberL = (memberl + 3 ) & (~3)        # round up
        samplel = len(self._ordered_samples)
        markerl = len(self._ordered_markers)

        cnti = cnto = 0
        stime = time.time()                    # showtime

        tell = 3;
        if snp_major:
#           pdb.set_trace()
            self._all = {}
            groupl = 32 # 32
            groupL = (groupl + 3 ) & (~3)
##15            self._bytes = bytearray( groupL >> 2 )
            for stride in range(0, memberl, groupl): # 0 32 64 .. 3124

#                printnl("stride {0}".format(stride))

                samples = self._ordered_samples[stride:stride+groupl] # 0:32, 32:64, 64:96
                vals = [ [] for x in range(0, groupl) ] # 0:32, 0:32
                File.seek(tell + stride / 4, 0) # 0 8 16 
                for r in self._ordered_markers: # 0, 1, 895103
                    snp = r[Snp.pid]
#                    if snp in self._all:
#                        self._bytes = self._all[snp]
#                    else:
                    self._bytes = bytearray( groupL >> 2 )
                    self._all[snp] = self._bytes
                    rl = File.readinto(self._bytes) # persons 8
                    File.seek( (memberL-groupl) / 4, 1) # (3124-32)/4 781-8 == 773
                printnl("1 full block {0:.3f} sec".format(time.time()-stime))

                for group in range(0, groupl, 4):             # 0, 4, 8, .. 32; 0   4
                    btime = time.time()
                    for r in self._ordered_markers: # 0, 1, 895103
                        snp = r[Snp.pid]
                        self._bytes = self._all[snp]
                        alleles = r[Snp.ab]
                        aminor  = 2 * alleles[0]
                        amajor  = 2 * alleles[1]

    #1                  for group in range(stride, stride+groupl, 4): # 0, 4, 8, .. 32; 32 36
    #15                    for group in range(0, groupl, 4):             # 0, 4, 8, .. 32; 0   4

    #                        printnl("group {0}".format(group))

                        i = 0;
    #1                      by4 = self._bytes[(group-stride)/4] # 0 1 2 8; 0 1
    #15                        by4 = self._bytes[group/4] # 0 1 2 8; 0 1
    #15                        for four in range(group, group+4):

    #                            printnl("four {0}".format(four))

                        if stride + group + 0 >= memberl:
                            break
                        by4 = self._bytes[group/4] # 0 1 2 8; 0 1
                        by = by4 & 3
                        if by == 0: # minor
                            ab = aminor
                        elif by == 1: # 0/0
                            ab = '00'
                        elif by == 2: # x/y
                            ab = alleles
                        else: # major
                            ab = amajor
                        r[Snp.cll] = ab
                        cnti += 1
                    printnl("{1} Snp.cll {0:.3f} sec".format(time.time()-btime, samples[group+0]))
                    self.store_sample(samples[group+0], options) # 2.5\
                    printnl("{1} store {0:.3f} sec".format(time.time()-btime, samples[group+0]))

                    btime = time.time()
                    for r in self._ordered_markers: # 0, 1, 895103
                        snp = r[Snp.pid]
                        self._bytes = self._all[snp]
                        alleles = r[Snp.ab]
                        aminor  = 2 * alleles[0]
                        amajor  = 2 * alleles[1]
                        if stride + group + 1 >= memberl:
                            break
                        by4 = self._bytes[group/4] # 0 1 2 8; 0 1
                        by4 >>= 2
                        by = by4 & 3
                        if by == 0: # minor
                            ab = aminor
                        elif by == 1: # 0/0
                            ab = '00'
                        elif by == 2: # x/y
                            ab = alleles
                        else: # major
                            ab = amajor
                        r[Snp.cll] = ab
                        cnti += 1
                    printnl("{1} Snp.cll {0:.3f} sec".format(time.time()-btime, samples[group+1]))
                    self.store_sample(samples[group+1], options) # 2.5\
                    printnl("{1} store {0:.3f} sec".format(time.time()-btime, samples[group+1]))

                    btime = time.time()
                    for r in self._ordered_markers: # 0, 1, 895103
                        snp = r[Snp.pid]
                        self._bytes = self._all[snp]
                        alleles = r[Snp.ab]
                        aminor  = 2 * alleles[0]
                        amajor  = 2 * alleles[1]
                        if stride + group + 2 >= memberl:
                            break
                        by4 = self._bytes[group/4] # 0 1 2 8; 0 1
                        by4 >>= 4
                        by = by4 & 3
                        if by == 0: # minor
                            ab = aminor
                        elif by == 1: # 0/0
                            ab = '00'
                        elif by == 2: # x/y
                            ab = alleles
                        else: # major
                            ab = amajor
                        r[Snp.cll] = ab
                        cnti += 1
                    printnl("{1} Snp.cll {0:.3f} sec".format(time.time()-btime, samples[group+2]))
                    self.store_sample(samples[group+2], options) # 2.5\
                    printnl("{1} store {0:.3f} sec".format(time.time()-btime, samples[group+2]))

                    btime = time.time()
                    for r in self._ordered_markers: # 0, 1, 895103
                        snp = r[Snp.pid]
                        self._bytes = self._all[snp]
                        alleles = r[Snp.ab]
                        aminor  = 2 * alleles[0]
                        amajor  = 2 * alleles[1]
                        if stride + group + 3 >= memberl:
                            break
                        by4 = self._bytes[group/4] # 0 1 2 8; 0 1
                        by4 >>= 6
                        by = by4 & 3
                        if by == 0: # minor
                            ab = aminor
                        elif by == 1: # 0/0
                            ab = '00'
                        elif by == 2: # x/y
                            ab = alleles
                        else: # major
                            ab = amajor
                        r[Snp.cll] = ab
                        cnti += 1
                    printnl("{1} Snp.cll {0:.3f} sec".format(time.time()-btime, samples[group+3]))
                    self.store_sample(samples[group+3], options) # 2.5\
                    printnl("{1} store {0:.3f} sec".format(time.time()-btime, samples[group+3]))

#                printnl("1 full block {0:.3f} sec".format(time.time()-stime))
#                for s, val in zip(samples, vals):
#                    btime = time.time()
#                    for i, r in enumerate(self._ordered_markers):
#                        r[Snp.cll] = val[i] # 0. 2sec
#                    printnl("{1} Snp.cll {0:.3f} sec".format(time.time()-btime, s))
#                    self.store_sample(s, options) # 2.5
#                    printnl("{1} store {0:.3f} sec".format(time.time()-btime, s))
##15/1/05
                if self._process_count >= 120:
                    return
##15/1/05

                if options.verbose:
                    printnl("#{0:2d} Sample {1}: defined snps {2:d}; unknown snps {3:d}; {4:.3f} sec".format(self._process_count, samples, cnti, cnto, time.time()-stime))
                self._process_count += groupl
                cnti = cnto = 0
                stime = time.time()
            return

        elif snp_major: # original version
#           pdb.set_trace()
            groupl = 32 # 32
            self._bytes = bytearray( (groupl + 3 ) >> 2)
            for stride in range(0, memberl, groupl): # 0 32 64 .. 3124

#                printnl("stride {0}".format(stride))

                samples = self._ordered_samples[stride:stride+groupl] # 0:32, 32:64, 64:96
                vals = [ [] for x in range(0, groupl) ] # 0:32, 0:32
                File.seek(tell + stride / 4, 0) # 0 8 16 
                for r in self._ordered_markers: # 0, 1, 895103
                    rl = File.readinto(self._bytes) # persons 8
                    File.seek( (memberL-groupl) / 4, 1) # (3124-32)/4 781-8 == 773
                    alleles = r[Snp.ab]
                    aminor  = 2 * alleles[0]
                    amajor  = 2 * alleles[1]

#1                  for group in range(stride, stride+groupl, 4): # 0, 4, 8, .. 32; 32 36
                    for group in range(0, groupl, 4):             # 0, 4, 8, .. 32; 0   4

#                        printnl("group {0}".format(group))

                        i = 0;
#1                      by4 = self._bytes[(group-stride)/4] # 0 1 2 8; 0 1
                        by4 = self._bytes[group/4] # 0 1 2 8; 0 1
                        for four in range(group, group+4):

#                            printnl("four {0}".format(four))

                            if stride + four >= memberl:
                                break
                            by = by4 & 3
                            by4 >>= 2
                            if by == 0: # minor
                                ab = aminor
                            elif by == 1: # 0/0
                                ab = '00'
                            elif by == 2: # x/y
                                ab = alleles
                            else: # major
                                ab = amajor
                            vals[four].append(ab)
                            cnti += 1

                printnl("1 full block {0:.3f} sec".format(time.time()-stime))
                for s, val in zip(samples, vals):
                    btime = time.time()
                    for i, r in enumerate(self._ordered_markers):
                        r[Snp.cll] = val[i] # 0. 2sec
                    printnl("{1} Snp.cll {0:.3f} sec".format(time.time()-btime, s))
                    self.store_sample(s, options) # 2.5
                    printnl("{1} store {0:.3f} sec".format(time.time()-btime, s))
##15/1/05
                if self._process_count >= 120:
                    return
##15/1/05

                if options.verbose:
                    printnl("#{0:2d} Sample {1}: defined snps {2:d}; unknown snps {3:d}; {4:.3f} sec".format(self._process_count, samples, cnti, cnto, time.time()-stime))
                self._process_count += groupl
                cnti = cnto = 0
                stime = time.time()
            return

        else: # individual major
            self._bytes = bytearray( (markerl + 3 ) >> 2)
            i = 0;
            for Sample in self._ordered_samples:
                rl = File.readinto(self._bytes)
                for i4 in range(0, markerl, 4):
                    by4 = self._bytes[i4/4]
                    print("{0} {1}(ex {2}) {3:x}".format(Sample, i4, rl, by4)) #r
                    for i in range(i4, i4+4):
                        if i >= markerl:
                            break
                        by = by4 & 3
                        by4 >>= 2
                        r = self._ordered_markers[i]
                        if by == 0: # minor
                            r[Snp.cll] = 2 * r[Snp.ab][0]
                        elif by == 1: # 0/0
                            r[Snp.cll] = '00'
                        elif by == 2: # x/y
                            r[Snp.cll] = r[Snp.ab]
                        else: # major
                            r[Snp.cll] = 2 * r[Snp.ab][1]
                        name    = r[Snp.rs]
                        r[Snp.qul] = 0.0
                        cnti += 1
                        if r[Snp.chr] == 24:
                            print("{0} {1} {2} {3} ".format(by, r[Snp.cll], name, r[Snp.ab])) #r
                    printnl("")  #r
                self.store_sample(Sample, options)
                if options.verbose:
                    printnl("#{0:2d} Sample {1}: defined snps {2:d}; unknown snps {3:d}; {4:.3f} sec".format(self._process_count, Sample, cnti, cnto, time.time()-stime))
                self._process_count += 1
                cnti = cnto = 0
                stime = time.time()
            return



