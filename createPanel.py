import argparse

from os import listdir
from os.path import isfile, join

from Bio import SeqIO
import json


def parse_fasta(fastaFiles):
    
    #print (fastaFiles)
    for file in fastaFiles:
        #print(args.dir_fasta+"/"+file)
        #print(file)
        with open(args.dir_fasta+"/"+file) as handle:
            for record in SeqIO.parse(handle, "fasta"):
                #print(record.id)
                refs[file]= record
                records.append(record)
                #print(len(record.seq))

def getIfForFasta(corres_file):

    idFasta = {}
    with open(corres_file, 'r') as ef:
        for line in ef:
            line = line.rstrip('\n')
            
            tab  = line.strip().split('\t')
            idFasta[tab[3]] =tab[4];

                                      

def parse_correspondance(corres_file):
    
    tmpder="" 
    shift=1
    amplicons =[]
    with open(corres_file, 'r') as ef:
        for line in ef:
            line = line.rstrip('\n')
            
            tab  = line.strip().split('\t')

            #print (tab[0])
            #print (tab[4])
            #print (tab[3])
            #print (refs[tab[3]].id)
            #print (len(refs[tab[3]].seq))
            #print("###########")
            
            #SARS_coronavirus_1_2	 TGTTGGACTGAGACTGACCT	GCCTCATAAAACTCAGGTTCCC	SARS_coronavirus.fasta	SARS-cov2	SARS-cov2a	15793	16166
            #SARS_coronavirus_1_2	 AGGTGACTATGGTGATGCTGT	GACTCTTACCAGTACCAGGTGG	SARS_coronavirus.fasta	SARS-cov2	SARS-cov2b	16800	17062
            #SARS_coronavirus_1_2	CATTCCCACCAACAGAGCCT	TGGCTCTTTCAAGTCCTCCC	SARS_coronavirus.fasta	SARS-cov2	SARS-cov2c	29292	29654
            # #tabgenes["adeno1"]= {"start": 1, "end": 30,"strand":1,"refs":"adneno1"}
            
            
            
            if(tab[3] == tmpder):
                print (tab[3])

                shift -= len(refs[tab[3]].seq)+1

                start = shift + int(tab[6])
                end = shift + int(tab[7])
                # primers -> start end
                amplicons.append([start,end]);

                tabgenes[tab[4]]["amplis"] += ","+tab[5]

                shift = shift + len(refs[tab[3]].seq)+1

            else:
                
                start = shift + int(tab[6])
                end = shift + int(tab[7])
                # primers -> start end
                amplicons.append([start,end]);

                
                tabgenes[tab[4]]= {"start": shift, "end":shift +len(refs[tab[3]].seq),"strand":1,"refs":tab[4],"amplis":tab[5]}
                refs[tab[3]].id = tab[4]
                refs[tab[3]].name = ""
                refs[tab[3]].description = ""

                print(refs[tab[3]])
                print("-------")
                shift = shift + len(refs[tab[3]].seq)+1

            
            

            tmpder = tab[3]

            #if tab[0] != "pos":
        label["length"] =shift-1
        label["genes"]=tabgenes
        primers["amplicons"]=amplicons
               




if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='create Rampart Design')
    parser.add_argument('--correspondance', '-c', type=str, dest='correspondance_file', required=True, help='correspondance file [tsv]')
    parser.add_argument('--fasta', '-f', type=str, dest='dir_fasta', required=True, help='fasta directory [fasta]')
    parser.add_argument('--name', '-n', type=str, dest='panel_name', required=True, help='panel name [string]')

    args = parser.parse_args()

    refs = {}
    files = [f for f in listdir(args.dir_fasta) if isfile(join(args.dir_fasta, f))]   # array of all files in a directory

    records= []  # fasta record
    parse_fasta(files)

    
    label={}
    label["label"]=args.panel_name
    tabgenes ={}

    primers={}
    primers["name"]=args.panel_name + " primer scheme v1.0"
    amplicons  =[]

    
    annotations = parse_correspondance(args.correspondance_file)

    filegenome = open("genome.json", "w")
    filegenome.write(json.dumps(label,indent=4))
    filegenome.close()

    fileprimers= open("primers.json", "w")
    fileprimers.write(json.dumps(primers,indent=4))
    fileprimers.close()

    SeqIO.write(records, "references.fasta", "fasta")

    #print(json.dumps(label, indent=4))
    #print(json.dumps(primers, indent=4))

    
    #print (WT[1])
    #i =26654
    #if (i in WT):
    #    print ("ok")

    #print aa["Glu"] 
    

    







# genomes.json

# label={}
# label["label"]="PAN VHF"
# label["length"]=29220
# tab={}


# tab["adeno1"]= {"start": 1, "end": 30,"strand":1,"refs":"adneno1"}
# tab["adeno2"]= {"start": 1, "end": 30,"strand":1,"refs":"adneno1"}


# label["genes"]=tab

# print(json.dumps(label, indent=4))


# primer ={}
# primer["name"]="PAN VHF"
# amplicons=[]

# tab1 =[0,1]
# tab2 =[2,6]
# amplicons.append(tab1)
# amplicons.append(tab2)
# primer["amplicons"]=amplicons

# print(json.dumps(primer, indent=4))
