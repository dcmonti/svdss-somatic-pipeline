import pysam
import sys
import os

def tag_bam(in_bam, htags_file, out_bam):
    # Load haplotype mappings
    htags = {}
    if not os.path.exists(htags_file):
        print(f"Error: {htags_file} not found")
        sys.exit(1)
        
    with open(htags_file) as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                name, ht = parts[0], parts[1]
                htags[name] = int(ht)

    # Process BAM
    with pysam.AlignmentFile(in_bam, "rb") as inf:
        with pysam.AlignmentFile(out_bam, "wb", template=inf) as outf:
            for read in inf:
                if read.query_name in htags:
                    read.set_tag("HP", htags[read.query_name], "i")
                outf.write(read)

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python tag_bam.py <in.bam> <htags.txt> <out.bam>")
        sys.exit(1)
    tag_bam(sys.argv[1], sys.argv[2], sys.argv[3])
