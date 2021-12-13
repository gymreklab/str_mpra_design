#!/home/momaksimov/anaconda3/envs/r4.2/bin/python3

# about:

# modules
import os
import subprocess

# config
rawgit_url = 'https://raw.githubusercontent.com'
ref_files = {
    'hg38' : {'dir' : 'HipSTR-Tool/HipSTR-references/master/human', 'file' : 'hg38.hipstr_reference.bed.gz'},
    'mm10' : {'dir' : 'HipSTR-Tool/HipSTR-references/master/mouse', 'file' : 'mm10.hipstr_reference.bed.gz'}
}

# download the reference files
for ref, file in ref_files.items():
    cmd = 'wget {} -O {}'.format(os.path.join(rawgit_url, file['dir'], file['file']), file['file'])
    if not os.path.exists(file['file']):
        # print(cmd)
        subprocess.run(cmd, shell = True)

    # fix the hipstr reference with awk
    out_file = file['file'].replace('.bed.gz', '.reform.bed.gz')
    cmd = "zcat {} | awk '{{print $1,$2,$3,$6\"_\"$7}}' OFS='\t' | gzip -c > {}".format(file['file'], out_file)
    subprocess.run(cmd, shell = True)

# download the EMBL regulatory annotations
reg_builds = {
    'hg38': 'ftp://ftp.ensembl.org/pub/release-105/regulation/homo_sapiens/homo_sapiens.GRCh38.Regulatory_Build.regulatory_features.20210107.gff.gz',
    'mm10': 'ftp://ftp.ensembl.org/pub/release-102/regulation/mus_musculus/mus_musculus.GRCm38.Regulatory_Build.regulatory_features.20180516.gff.gz'
}
for ref, file in reg_builds.items():
    out_file = ref + '.reg_build.gff.gz'
    # cmd = 'wget {} -O {}'.format(file, os.path.basename(file))
    cmd = 'wget {} -O {}'.format(file, out_file)
    print(cmd)
    if not os.path.exists(out_file):
        # print(cmd)
        subprocess.run(cmd, shell = True)
