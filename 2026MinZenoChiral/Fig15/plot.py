dir_master = os.path.join(os.getcwd(),"hard_data_4site","Dorder_1div3_CBlim_gaugehof")
def para_to_dirname(Lx,Ly,V,dirD):
    return f"Lx{Lx}Ly{Ly}V{V:.2f}RCBlimD{dirD}_new"
def im_to_j_str(instr):
    instr = instr.replace('im', 'J')
    instr = instr.replace(' ', '')
    return complex(instr)
def read_csv_juliaim(file_path):
    df = pd.read_csv(file_path,header=None)
    df = df.applymap(im_to_j_str)
    return df.to_numpy()
def read_csv_juliare(file_path):
    df = pd.read_csv(file_path,header=None)
    # df = df.applymap(im_to_j_str)
    return df.to_numpy()
def largest_D(regex, data_path, num):
    tot_D = []
    pattern = re.compile(regex)
    for file in os.listdir(data_path):
        m = pattern.search(file)
        if m:
            D = int(m.group(1))
            tot_D.append(D)
    tot_D.sort(reverse=True)
    return sorted(tot_D[:num])
def all_D(regex, data_path):
    tot_D = []
    pattern = re.compile(regex)
    for file in os.listdir(data_path):
        m = pattern.search(file)
        if m:
            D = int(m.group(1))
            tot_D.append(D)
    tot_D.sort(reverse=True)
    return sorted(tot_D)
thisdat =  (24, 3, 1, 2400)
Ly = thisdat[1]
dir_para = os.path.join(dir_master,para_to_dirname(*thisdat))
mpsDlist = largest_D(r"EE_D(\d+).csv", dir_para, 8)
fig,ax[0]=plt.subplots(1,2, #1 row 2 columns
                    figsize=(14,6),  #12 widht for single column, 6 height for each panel
                    layout="constrained"
                   )
mpsDlist = mpsDlist[1:-1:2]
for (idx,mpsD) in enumerate(mpsDlist):
    EE_dat = read_csv_juliare(os.path.join(dir_para,f"EE_D{mpsD}.csv"))
    xplt_step = np.arange(0,EE_dat.shape[0],2*Ly)
    if idx == len(mpsDlist)-1:
        ax[0][0].plot(xplt_step/EE_dat.shape[0],EE_dat[xplt_step,0],label=f"$D_{{mps}}={mpsD}$",c="C{}".format(idx),linewidth=3,linestyle="--")
    else:
        ax[0][0].plot(xplt_step/EE_dat.shape[0],EE_dat[xplt_step,0],label=f"$D_{{mps}}={mpsD}$")

overlap_mat = read_csv_juliare(os.path.join(dir_para,f"overlap_mat.csv"))
mpsDlist = all_D(r"EE_D(\d+).csv", dir_para)
Dslice = np.arange(0,len(mpsDlist),2)
overlap_mat = overlap_mat[Dslice,:][:,Dslice]
mpsDlist = [mpsDlist[i] for i in Dslice]
# heatmap using overlap_mat with axes as mpsDlist
im = ax[0][1].imshow(overlap_mat, cmap='viridis', interpolation='nearest')
ax[0][1].set_xticks(np.arange(len(mpsDlist)))
ax[0][1].set_yticks(np.arange(len(mpsDlist)))
ax[0][1].set_xticklabels(mpsDlist)
ax[0][1].set_yticklabels(mpsDlist)
ax[0][1].set_xlabel(r"$D$")
ax[0][1].set_ylabel(r"$D$")  
ax[0][1].set_title(fr"$\langle \psi_{{D_i}} | \psi_{{D_j}} \rangle $")
fig.colorbar(im, ax=ax[0][1], fraction=0.046, pad=0.04)

ax[0][0].set_xlabel("Lx")
ax[0][0].set_ylabel(r"$S_{vN}$")
ax[0][0].legend()
ax[0][0].text(0.02, 0.95, "(a)", transform=ax[0][0].transAxes, va='top', ha='left')
ax[0][1].text(0.02, 0.95, "(b)", transform=ax[0][1].transAxes, va='top', ha='left')
fig.savefig(os.path.join(dir_fig,"SI_gs_EE_convergence.pdf"))