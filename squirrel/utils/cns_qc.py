#!/usr/bin/env python3
import sys
import os
from squirrel.utils.log_colours import green,cyan
import select
from Bio import SeqIO
from Bio import AlignIO
from Bio.Align.AlignInfo import SummaryInfo
import collections
import csv
from squirrel.utils.config import *
from squirrel.utils.qc_flags import get_flag_types, format_flag_types, SUPPLEMENTARY_MASK_CHAR
import math
import baltic as bt
import matplotlib as mpl
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd

plt.switch_backend('Agg') 


mpl.rcParams.update({'font.size': 18})

new_rc_params = {'text.usetex': False,
"svg.fonttype": 'none'
}
mpl.rcParams.update(new_rc_params)
plt.rcParams['font.family'] = 'Helvetica'


def find_assembly_refs(cwd,assembly_refs,config):
    refs = []
    ref_ids = []
    if not assembly_refs:
        print(cyan(f'Note: no assembly references supplied.\nDefaulting to installed assembly references:'))
        for record in SeqIO.parse(config[KEY_ASSEMBLY_REFERENCES],"fasta"):
            refs.append(record)
            ref_ids.append(record.id)
        for i in ref_ids:
            print(f"- {i}")
    else:
        path_to_try = os.path.join(cwd,assembly_refs)
        try:
            for record in SeqIO.parse(path_to_try,"fasta"):
                refs.append(record)
                ref_ids.append(record.id)
                
        except:
            sys.stderr.write(cyan(f'Error: cannot find/parse reference fasta file at: ') + f'{path_to_try}\n' + cyan('Please check file path and format.\n'))
            sys.exit(-1)

        print(green(f'Assembly references supplied:'))
        for i in ref_ids:
            print(f"- {i}")

    config[KEY_ASSEMBLY_REFERENCES] = ref_ids

    return refs

def recurse_back(node,root_node):
    path = [node.traits["label"]]
    p = node.parent
    root_name = root_node.traits["label"]
    while p.traits["label"] != root_name:
        path.append(p.traits["label"])
        p = p.parent

    path.append(root_name)
    return path

def get_path_to_root(treefile):
    
    """
    traces back from a given tip through each parent 
    and returns a list of branches that make up the 
    phylo path from root to tip

    """
    my_tree=bt.load_nexus(treefile,treeType="divergence",absoluteTime=False)
    root_node = ""
    for k in my_tree.Objects:
        current_node = k
        if not root_node:
            root_node = k

        if k.branchType == 'leaf':
            current_node.traits["label"]=k.name
            
            node_name = current_node.traits["label"]
            try:
                parent_name = current_node.parent.traits["label"]
            except:
                continue
            
    
    branch_paths = {}
    
    for k in my_tree.Objects:
        current_node = k
        if current_node.branchType == 'leaf':
            path = recurse_back(current_node,root_node)
            branch_path = []
            for i in range(len(path)-1, 0, -1):
                try:
                    branch = f"{path[i]}_{path[i-1]}"
                    branch_path.append(branch)
                except:
                    print("breaks",path)
#             print(current_node.traits["label"])
#             print(branch_path)
            branch_paths[current_node.traits["label"]] = branch_path
    return branch_paths


def read_in_branch_snps(branch_snps):
    branch_snps_dict = collections.defaultdict(list)
    with open(branch_snps,"r") as f:
        reader = csv.DictReader(f)
        for row in reader:
            branch = f"{row['parent']}_{row['child']}"
            branch_snps_dict[branch].append((row['site'],row['snp'],row['dimer'])) 
    return branch_snps_dict

def get_seq_at_node(state_file,nodename):
    
    """
    returns a dict keys off 1-based positions in the genome
    and the value is a list of tuples (id, base) at a given node
    allows you to look up for a given site what the base is for a
    given internal node or tip
    """
    seq = ""
    with open(f"{state_file}","r") as f:
        for l in f:

            if not l.startswith("#"):
                try:
                    node,site,state,probA,probC,probG,probT = l.rstrip("\n").split("\t")
                except:
                    print(l)
                    break
                if node == nodename:
                    seq+=state

    return seq

def load_assembly_refs(assembly_refs):

    refs = {}
    for record in assembly_refs:
        refs[record.id] = record.seq
    return refs


def flag_reversions(branch_paths, branch_snp_dict,state_file, refs):
    root_node = get_seq_at_node(state_file,"Node1")
    possible_reversions = []
    branch_reversions = collections.defaultdict(set)
    snp_to_branch = {}
    will_be_reverted = collections.defaultdict(set)
    for tip in branch_paths:
        path_snps = []
        for branch in branch_paths[tip]:
            snps = branch_snp_dict[branch]
            for i in snps:
                
                if i[0] in [j[0] for j in path_snps]:
                    base = int(i[0])
                    
                    allele = i[1][-1]
                    
                    branch_reversions[branch].add(f"{base}{allele}")
                    will_be_reverted[snp_to_branch[i[0]]].add(f"{base}{i[1][0]}")
                    reversion_to = []
                    
                    ref_alleles = []
                    for ref in refs:
                        var = refs[ref][base-1]
                        ref_alleles.append(f"{ref}:{var}")
                        if allele == var:
                            reversion_to.append(ref)
                        
                    root_var = root_node[base-1]
                    if allele == root_var:
                        reversion_to.append("Root")
                    
                    original_snp = [k for k in path_snps if k[0] == i[0]][0]
                    
                    possible_reversions.append({
                        "taxon":tip,
                        "site":i[0],
                        "original_snp": original_snp[1],
                        "original_branch":snp_to_branch[i[0]],
                        "reversion_branch":branch,
                        "dinucleotide_context": original_snp[2],
                        "reversion_snp": i[1],
                        "reference_alleles": ";".join(ref_alleles),
                        "root_allele":root_node[base-1],
                        "reversion_to":";".join(reversion_to)
                    })

                
                snp_to_branch[i[0]] = branch
                path_snps.append(i)
    if branch_reversions:
        print(green("Reversions flagged:"))
        for i in branch_reversions:
            for j in branch_reversions[i]:
                print(f"- {j} ({i})")
    return possible_reversions,branch_reversions,will_be_reverted


def flag_convergence(treefile, branch_snp_dict):
    snp_to_branch = collections.defaultdict(set)
    branch_convergence = collections.defaultdict(set)

    my_tree=bt.load_newick(treefile,treeType="divergence")

    for k in my_tree.Objects:
        current_node = k
        if k.branchType == 'leaf':
            current_node.traits["label"]=k.name
            node_name = current_node.traits["label"]
            
        try:
            parent_name = current_node.parent.traits["label"]
            node_name = current_node.traits["label"]
        except:
            continue
        
        branch = f"{parent_name}_{node_name}"

        snps = branch_snp_dict[branch]
        for i in snps:
            snp_to_branch[i].add(branch)
    convergent_snps= []
    for snp in snp_to_branch:
        if len(snp_to_branch[snp])> 1:
            report_snp = f"{snp[1][0]}{snp[0]}{snp[1][-1]}"
            convergent_snps.append(report_snp)
            for branch in snp_to_branch[snp]:
                branch_convergence[branch].add(report_snp)

    if convergent_snps:
        print("Convergent snps flagged:")
        for i in convergent_snps:
            print(f"- {i}")
    return branch_convergence


def make_reversion_tree_figure(outfile,branch_snps,branch_reversions,will_be_reverted,treefile,w,h):
    
    branch_snps_dict = read_in_branch_snps(branch_snps)

    my_tree=bt.load_newick(treefile,treeType="divergence")

    
    r2t = 200000*my_tree.treeHeight #rough number of snps root to tip
    increment = my_tree.treeHeight/(r2t*1.5) # divide the tree height by about twice the num of r2t snps
    # print(w,h)
    if w==None or w=="None":
        if r2t < 200:
            width = int(math.sqrt(r2t)*3)
        else:
            width = 25
    else:
        width = float(w)

    if h == None or h =="None":
        if my_tree.ySpan < 300:
            height = int(math.sqrt(my_tree.ySpan)*2)
        else:
            height = 40
    else:
        height = float(h)
    w,h = width,height
    fig,ax = plt.subplots(figsize=(w,h),facecolor='w')

    x_attr=lambda k: k.height ## x coordinate of branches will be absoluteTime attribute
    su_func=lambda k: 50-30*k.height/my_tree.treeHeight ## size of tips
    s_func=lambda k: 50-20*k.height/my_tree.treeHeight ## size of tips
    c_func=lambda k: "dimgrey"

    increment = my_tree.treeHeight/150
    my_tree.plot_tree(ax,xCoordinateFxn=x_attr) ## plot branches
    my_tree.plot_points(ax,pointSizeFxn=s_func,colourFxn=c_func,xCoordinateFxn=x_attr) ## plot circles at tips
    mpl.rcParams['font.family'] = 'sans-serif'

    target_func=lambda k: k.is_leaf() ## which branches will be annotated
    text_func=lambda k: k.name ## what text is plotted
    text_x_attr=lambda k: k.height+(increment*4) ## where x coordinate for text is

    my_tree.plot_text(ax,xCoordinateFxn=text_x_attr,targetFxn=target_func,textContentFxn=text_func) #
    
    for k in my_tree.Objects:
        current_node = k
        if k.branchType == 'leaf':
            current_node.traits["label"]=k.name

        node_name = current_node.traits["label"]
        try:
            parent_name = current_node.parent.traits["label"]
        except:
            continue
        branch_name= f"{parent_name}_{node_name}"
        
        if branch_name in branch_snps_dict:
            snps = []
            reversions = []
            tb_reversions = []
            if branch_name in branch_reversions:
                for s in branch_reversions[branch_name]:
                    reversions.append(s)
#                 print(branch_name, len(branch_snps_dict[branch_name]))
            if branch_name in will_be_reverted:
                for s in will_be_reverted[branch_name]:
                    tb_reversions.append(s)
            snp_placement = current_node.parent.height + increment
            rev_placement = (current_node.parent.height + current_node.height)/2
            tb_rev_placement = (current_node.parent.height + current_node.height)/2
            for s in branch_snps_dict[branch_name]:
                site,snp,dimer = s
                if snp == "G->A":
                    if dimer in ["GA"]:
                        snps.append((1,"#995e62"))
                    else:
                        snps.append((2,"#d9b660"))
                elif snp == "C->T":
                    if dimer in ["TC"]:
                        snps.append((1,"#995e62"))
                    else:
                        snps.append((2,"#d9b660"))
                else:
                    snps.append((2,"#d9b660"))
            
            for reversion in reversions:
                plt.text(s=reversion,x=rev_placement,y=k.y+0.5,rotation="vertical")
                plt.scatter([rev_placement],[k.y],color="black",s=150,marker=8)
                rev_placement += 3*increment
            for tb_reversion in tb_reversions:
                plt.text(s=tb_reversion,x=tb_rev_placement,y=k.y+0.5,rotation="vertical")
                plt.scatter([tb_rev_placement],[k.y],color="black",s=150,marker=9)
                tb_rev_placement += 3*increment

            for snp in sorted(snps, key = lambda x : x[0]):
                plt.scatter([snp_placement],[k.y+0.5],color=snp[1],s=30)
                snp_placement += increment

    [ax.spines[loc].set_visible(False) for loc in ['top','right','left','bottom']]
    ax.tick_params(axis='y',size=0)
    ax.tick_params(axis='x',size=0)

    ax.set_yticklabels([])
    ax.set_xticklabels([])

    plt.savefig(f"{outfile}.svg",bbox_inches='tight')
    plt.savefig(f"{outfile}.png",bbox_inches='tight', 
                   transparent=True)
    # plt.show()

def make_convergence_tree_figure(outfile,branch_snps,branch_convergence,treefile,w,h):
    
    branch_snps_dict = read_in_branch_snps(branch_snps)

    my_tree=bt.load_newick(treefile,treeType="divergence")
    r2t = 200000*my_tree.treeHeight #rough number of snps root to tip
    increment = my_tree.treeHeight/(r2t*1.5) # divide the tree height by about twice the num of r2t snps
    # print(w,h)
    if w==None or w=="None":
        if r2t < 200:
            width = int(math.sqrt(r2t)*3)
        else:
            width = 25
    else:
        width = float(w)

    if h == None or h =="None":
        if my_tree.ySpan < 300:
            height = int(math.sqrt(my_tree.ySpan)*2)
        else:
            height = 40
    else:
        height = float(h)
    w,h = width,height
    fig,ax = plt.subplots(figsize=(w,h),facecolor='w')

    x_attr=lambda k: k.height ## x coordinate of branches will be absoluteTime attribute
    su_func=lambda k: 50-30*k.height/my_tree.treeHeight ## size of tips
    s_func=lambda k: 50-20*k.height/my_tree.treeHeight ## size of tips
    c_func=lambda k: "dimgrey"

    increment = my_tree.treeHeight/150
    my_tree.plot_tree(ax,xCoordinateFxn=x_attr) ## plot branches
    my_tree.plot_points(ax,pointSizeFxn=s_func,colourFxn=c_func,xCoordinateFxn=x_attr) ## plot circles at tips
    mpl.rcParams['font.family'] = 'sans-serif'

    target_func=lambda k: k.is_leaf() ## which branches will be annotated
    text_func=lambda k: k.name ## what text is plotted
    text_x_attr=lambda k: k.height+(increment*4) ## where x coordinate for text is

    my_tree.plot_text(ax,xCoordinateFxn=text_x_attr,targetFxn=target_func,textContentFxn=text_func) #
    
    for k in my_tree.Objects:
        current_node = k
        if k.branchType == 'leaf':
            current_node.traits["label"]=k.name

        node_name = current_node.traits["label"]
        try:
            parent_name = current_node.parent.traits["label"]
        except:
            continue
        branch_name= f"{parent_name}_{node_name}"
        
        if branch_name in branch_snps_dict:
            snps = []
            convergent_snps = []
            if branch_name in branch_convergence:
                for s in branch_convergence[branch_name]:
                    convergent_snps.append(s)
#                 print(branch_name, len(branch_snps_dict[branch_name]))

            snp_placement = current_node.parent.height + increment
            c_placement = (current_node.parent.height + current_node.height)/2
            for s in branch_snps_dict[branch_name]:
                site,snp,dimer = s
                if snp == "G->A":
                    if dimer in ["GA"]:
                        snps.append((1,"#995e62"))
                    else:
                        snps.append((2,"#d9b660"))
                elif snp == "C->T":
                    if dimer in ["TC"]:
                        snps.append((1,"#995e62"))
                    else:
                        snps.append((2,"#d9b660"))
                else:
                    snps.append((2,"#d9b660"))
            
            for c_snp in convergent_snps:
                plt.text(s=c_snp,x=c_placement,y=k.y+0.5,rotation="vertical")
                plt.scatter([c_placement],[k.y],color="black",s=150,marker="d")
                c_placement += 2*increment

            for snp in sorted(snps, key = lambda x : x[0]):
                plt.scatter([snp_placement],[k.y+0.5],color=snp[1],s=30)
                snp_placement += increment

    [ax.spines[loc].set_visible(False) for loc in ['top','right','left','bottom']]
    ax.tick_params(axis='y',size=0)
    ax.tick_params(axis='x',size=0)

    ax.set_yticklabels([])
    ax.set_xticklabels([])

    plt.savefig(f"{outfile}.svg",bbox_inches='tight')
    plt.savefig(f"{outfile}.png",bbox_inches='tight', 
                   transparent=True)

def check_flag_N_content(input_fasta,exclude_file,config):
    with open(exclude_file,"w") as fw:
        writer=csv.DictWriter(fw, fieldnames = ["name","note"],delimiter=",",lineterminator="\n")
        writer.writeheader()
        c =0
        for record in SeqIO.parse(input_fasta,"fasta"):
            n_count = str(record.seq).upper().count("N")
            n_content = round(n_count/len(record),3)
            if n_content > 0.2:
                c +=1
                row = {
                    "name": record.description,
                    "note": f"N content is {n_content}"
                    }
                writer.writerow(row)
        print(green(f"{c} sequences flagged as high N content (>0.2): "),exclude_file)


def sliding_window(elements, window_size):
    
    if len(elements) <= window_size:
        return elements
    for i in range(len(elements)):
        print(elements[i:i+window_size])

def check_for_alignment_issues(alignment,outgroup_ids):
    bases = ["A","T","G","C"]
    
    with open(alignment,"r") as f:
        aln = AlignIO.read(f, "fasta")
        aln_len = len(aln[0])
        
        snp_cols = set()

        #dict keyed by sequence and values a set of indexes
        unique_mutations = collections.defaultdict(set)
        

        snps_near_n = collections.defaultdict(set)
        snps_near_gap = collections.defaultdict(set)

        for i in range(aln_len):
            
            col = set()
            
            for s in aln:
                #find the columns with variable sites
                if s.seq[i] in bases:

                    col.add(s.seq[i])
                    
            if col:
                if len(col)>1:
                    #do this for only the variable sites to save time & memory
                    snp_cols.add(i)
                    
                    col_dict = collections.defaultdict(list)
                    #get majority base for that site
                    col_counter = collections.Counter()
                    for s in aln:
                        col_dict[s.seq[i]].append(s.id)
                        if s.seq[i] in bases:
                            col_counter[s[i]]+=1
                        
                    cns = col_counter.most_common(1)[0][0]

                    for j in col_dict:
                        # only real bases count as unique mutations (not N, gaps or masked sites)
                        if j in bases and len(col_dict[j]) == 1:
                            unique_mutations[col_dict[j][0]].add(i)
                    
                    # if the snp is within a couple bases of an N, may be an issue with coverage/ alignment
                    for s in aln:
                        # if the variant itself isn't n and isn't the majority base
                        if s[i] not in ["N","-",SUPPLEMENTARY_MASK_CHAR] and s[i] != cns:
                            
                            if "N" in s.seq[i-2:i+3]:
                                snps_near_n[s.id].add(i)

                    for s in aln:
                        if s[i] not in ["N","-",SUPPLEMENTARY_MASK_CHAR] and s[i] != cns:
                            if "-" in s.seq[i-1:i+2]:
                                snps_near_gap[s.id].add(i)
    
        clustered_snps = collections.defaultdict(set)
        clustered_sites = set()
        for s in aln:
            unique = unique_mutations[s.id]
            s_unique = sorted(unique)
            for i,val in enumerate(s_unique):

                if len(s_unique) > i+1:
                    # if a second snp is within a couple bases
                    if s_unique[i+1] < val+2:
                        clustered_snps[s.id].add(val)
                        clustered_snps[s.id].add(s_unique[i+1])

                if len(s_unique) > i+2:
                    # if three snps are within 10 bases
                    if s_unique[i+2] < val+10:
                        clustered_snps[s.id].add(val)
                        clustered_snps[s.id].add(s_unique[i+1])
                        clustered_snps[s.id].add(s_unique[i+2])

        
        sites_to_mask = {}
        
        for s in aln:
            if s.id not in outgroup_ids:

                if s.id in clustered_snps:
                    sites = [i+1 for i in sorted(clustered_snps[s.id])]
                    for site in sites:
                        if site not in sites_to_mask:
                            sites_to_mask[site] = {
                                "Name": site,
                                "Minimum": site,
                                "Maximum": site,
                                "Length": 1,
                                "present_in": [s.id],
                                "note": {"clustered_snps"}
                            }
                        else:
                            sites_to_mask[site]["present_in"].append(s.id)
                            sites_to_mask[site]["note"].add("clustered_snps")
                        
                if s.id in snps_near_n:
                    sites = [i+1 for i in sorted(snps_near_n[s.id])]
                    for site in sites:
                        if site not in sites_to_mask:
                            sites_to_mask[site] = {
                                "Name": site,
                                "Minimum": site,
                                "Maximum": site,
                                "Length": 1,
                                "present_in": [s.id],
                                "note": {"N_adjacent"}
                            }
                        else:
                            sites_to_mask[site]["present_in"].append(s.id)
                            sites_to_mask[site]["note"].add("N_adjacent")
            
                if s.id in snps_near_gap:
                    sites = [i+1 for i in sorted(snps_near_gap[s.id])]
                    for site in sites:
                        if site not in sites_to_mask:
                            sites_to_mask[site] = {
                                "Name": site,
                                "Minimum": site,
                                "Maximum": site,
                                "Length": 1,
                                "present_in": [s.id],
                                "note": {"gap_adjacent"}
                            }
                        else:
                            sites_to_mask[site]["present_in"].append(s.id)
                            sites_to_mask[site]["note"].add("gap_adjacent")

        print(green(f"Number of possibly problematic SNPs: "),len(sites_to_mask))
        return sites_to_mask

def merge_flagged_sites(sites_to_mask,branch_reversions,branch_convergence,out_report):

    for branch in branch_reversions:
        for j in branch_reversions[branch]:
            
            site = int(j[:-1])
            allele = j[-1]
            if site not in sites_to_mask:
                sites_to_mask[site] = {
                            "Name": site,
                            "Minimum": site,
                            "Maximum": site,
                            "Length": 1,
                            "present_in": [f"{j}|{branch}"],
                            "note": {"reversion"}
                        }
            else:
                sites_to_mask[site]["present_in"].append(f"{j}|{branch}")
                sites_to_mask[site]["note"].add("reversion")
    
    for branch in branch_convergence:
        for snp in branch_convergence[branch]:
            site = int(snp[1:-1])
            if site not in sites_to_mask:
                sites_to_mask[site] = {
                            "Name": site,
                            "Minimum": site,
                            "Maximum": site,
                            "Length": 1,
                            "present_in": [f"{snp}|{branch}"],
                            "note": {"convergent_snp"}
                        }
            else:
                sites_to_mask[site]["present_in"].append(f"{snp}|{branch}")
                sites_to_mask[site]["note"].add("convergent_snp")

    with open(out_report,"w") as fw:
        writer = csv.DictWriter(fw,lineterminator="\n",fieldnames=["Name","Minimum","Maximum","Length","present_in","note","flag_type"])
        writer.writeheader()

        for site in sorted(sites_to_mask):
            row = sites_to_mask[site]
            new_row = row
            if len(row["present_in"]) > 10:
                new_row["present_in"] = "many"
            else:
                new_row["present_in"] = ";".join(row["present_in"])
            new_row["flag_type"] = format_flag_types(get_flag_types(row["note"]))
            new_row["note"] = ";".join(sorted(row["note"]))
            writer.writerow(new_row)

def run_phylo_snp_checks(assembly_references,config,h):

    state_file = os.path.join(config[KEY_OUTDIR],f"{config[KEY_PHYLOGENY]}.state")
    treefile = os.path.join(config[KEY_OUTDIR],f"{config[KEY_PHYLOGENY]}")

    branch_snps = os.path.join(config[KEY_OUTDIR],f"{config[KEY_PHYLOGENY]}.branch_snps.reconstruction.csv")
    reversion_figure_out = os.path.join(config[KEY_OUTDIR],f"{config[KEY_OUTFILENAME]}.reversions_fig")
    convergence_figure_out = os.path.join(config[KEY_OUTDIR],f"{config[KEY_OUTFILENAME]}.convergence_fig")

    refs = load_assembly_refs(assembly_references)
    

    branch_snp_dict = read_in_branch_snps(branch_snps)
    branch_paths= get_path_to_root(treefile)

    possible_reversions,branch_reversions,will_be_reverted = flag_reversions(branch_paths, branch_snp_dict,state_file, refs)  
    branch_convergence = flag_convergence(treefile, branch_snp_dict)
    make_reversion_tree_figure(reversion_figure_out,branch_snps,branch_reversions,will_be_reverted,treefile,25,h)
    make_convergence_tree_figure(convergence_figure_out,branch_snps,branch_convergence,treefile,25,h)

    return branch_reversions, branch_convergence

def check_for_snp_anomalies(assembly_references,outgroup_ids,mask_file,config,h):

    alignment = os.path.join(config[KEY_OUTDIR],config[KEY_OUTFILENAME])
    branch_reversions, branch_convergence = {},{}

    if config[KEY_RUN_APOBEC3_PHYLO]:
        branch_reversions, branch_convergence = run_phylo_snp_checks(assembly_references,config,h)

    sites_to_mask = check_for_alignment_issues(alignment,outgroup_ids)

    merge_flagged_sites(sites_to_mask,branch_reversions,branch_convergence,mask_file)


