#!/usr/bin/env python3.7

"""
regex fastq
v2.0

Purpose: Extract a SINGLE subsequence based on fuzzy regex match
Input: fastq file
Output: extracted subsequences in fastq format

Version history:
v1.0: init
v2.0: allow multiple capture fields, will output as concatenated in the order they appear

Last modified by Peter Du on Oct 2024
"""


import sys, os, argparse
import regex
from tqdm import tqdm


def getParser():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter,
                                     add_help=True)
    req = parser.add_argument_group('required')
    opt = parser.add_argument_group('optional')

    req.add_argument('--fastq',
                     '-fq',
                     type=str,
                     help='fastq file',
                     required=True)
    req.add_argument('--regex',
                     '-r',
                     type=str,
                     help='regex pattern; e.g. .+(?:ACACC){e<=1}(?P<sgRNA>.{20}){e<=2}(?:GTTTA){e<=1}.+(?:TCTAGA){e<=1}(?P<UMI>.{16})(?:GCTAAGC){e<=1}',
                     required=True)
    opt.add_argument('--quiet',
                     '-q',
                     help='suppress progress bar',
                     action='store_true')
    return parser


def main():
    args = getParser().parse_args()
    infile = args.fastq
    pattern = args.regex
    re_pattern = r'\?P<([^>]+)>'
    groups = regex.findall(re_pattern, pattern)
    name = '_'.join(groups)

    outfile = os.path.splitext(infile)[0] + '_' + name + '.fastq'

    with open(infile, 'r') as f:
        with open(outfile, 'w') as o:
            idxes = []
            stack = []
            subseq = None
            n_reads = 0
            n_match = 0
            for i, line in enumerate(tqdm(f, disable=args.quiet)):

                if i % 4 == 0:  # read name
                    stack.append(line)
                elif i % 4 == 1:  # sequence
                    match = regex.search(pattern, line, regex.BESTMATCH)
                    if match and (len(match.groups()) == len(groups)):
                        subseqs = [match.groupdict()[k] for k in groups]
                        subseq = ''.join(subseqs).strip()
                        idxes = [_ for i, _ in enumerate(match.regs) if i!=0]

                        stack.append(subseq+'\n')
                elif i % 4 == 2:  # separator
                    stack.append(line)
                elif i % 4 == 3:  # quality
                    qual = ''
                    for idx in idxes:
                        qual += line[idx[0]:idx[1]].strip()

                    stack.append(qual+'\n')

                    if subseq:
                        o.writelines(stack)
                        n_match += 1
                    idxes = []
                    stack = []
                    subseq = None
                    n_reads += 1

            print('Reads with regex match: {}/{} ({:.2f}%)'.format(n_match, n_reads, n_match/n_reads*100))


if __name__ == '__main__':
    main()
