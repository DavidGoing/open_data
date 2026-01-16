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
dir_graviton_dat = os.path.join(os.getcwd(),"hard_data_4site","Dorder_1div3_8site_new")
# dir_single_particle = os.path.join(os.getcwd(),"fig","2025-11-17")
# fig,ax=plt.subplots(1,1, #1 row 2 columns
#                     figsize=(6,6),  #12 widht for single column, 6 height for each panel
                    # layout="constrained")

dir_graviton_dat_18 = os.path.join(os.getcwd(),"hard_data_4site","Dorder_1div3_8site_new")
dir_graviton_dat_14 = os.path.join(os.getcwd(),"hard_data_4site","Dorder_1div3")
dir_graviton_dat_16 = os.path.join(os.getcwd(),"hard_data_4site","Dorder_1div3_6site")

this_dat_18 = (36, 8, 2, 1800)
this_dat_14 = (24, 6, 2,1, 600)
this_dat_16 = (48, 9, 2, 1200)

# dir_single_particle = os.path.join(os.getcwd(),"fig","2025-11-17")
# fig,ax=plt.subplots(1,2, #1 row 2 columns
                    # figsize=(12,6),  #12 widht for single column, 6 height for each panel
                    # layout="constrained"
                #    )
def para_to_dirname_18(Lx,Ly,V,dirD):
    return f"Lx{Lx}Ly{Ly}V{V:.2f}D{dirD}_right"
def para_to_dirname_16(Lx,Ly,V,dirD):
    return f"Lx{Lx}Ly{Ly}V{V:.2f}D{dirD}_flux"
def para_to_dirname_14(Lx,Ly,V,R,dirD):
    return f"Lx{Lx}Ly{Ly}V{V:.2f}R{R:.2f}D{dirD}_fi"
mpsD = 300
#Matplotlib settings
plt.rcParams['font.size'] = 15
plt.rc("axes",titlesize=30)
plt.rc("axes",labelsize=30)
plt.rc("legend",fontsize=25)
plt.rc("xtick",labelsize=25)
plt.rc("ytick",labelsize=25)
plt.rc('text', usetex=False)
 
#figure setting
fig,ax=plt.subplots(1,1,figsize=(11,6),facecolor="w",layout="constrained")
palette_phi= cm.inferno(np.linspace(0.1, 0.9, 4))
renormalize_c = []
color_idx = [0,1,2]
labels = [fr"$n_\phi = 1/4$",fr"$n_\phi = 1/6$",fr"$n_\phi = 1/8$"]
for (j,cs) in enumerate(["-"]):
    for (this_dat,dir_graviton_dat,para_to_dirname,eta,tidx) in zip([this_dat_14,this_dat_16,this_dat_18],[dir_graviton_dat_14,dir_graviton_dat_16,dir_graviton_dat_18],[para_to_dirname_14,para_to_dirname_16,para_to_dirname_18],0.16*np.array([0.25,1/6,1/8]),[0,1,2]):
        # eta = 0.08
        V = this_dat[2]
        dir_para = os.path.join(dir_graviton_dat,para_to_dirname(*this_dat))
        dir_tdvp = os.path.join(dir_para,f"Opm_NNN_chiral{cs}2_D{mpsD}_NNNN_ABsub")
        coor_dat = read_csv_juliaim(os.path.join(dir_tdvp,f"geo_coor_D{mpsD}.csv"))
        back_ground = read_csv_juliaim(os.path.join(dir_tdvp,f"geo_no_coor.csv"))
        coor_dat = coor_dat - back_ground
        Tlist = np.linspace(0,100,2001,endpoint=True)
        Tlist = Tlist[:coor_dat.shape[0]]
        # eta = 0.05
        wlist = np.arange(0,2,0.001)
        dft_mat = np.exp(1j * np.outer(wlist, Tlist))
        # coor_dat = coor_dat * np.exp(-eta * Tlist)
        coor_dat = coor_dat* np.exp(-eta * Tlist)[:,np.newaxis]
        coor_dat = coor_dat #- np.mean(coor_dat)
        fluxsq = ["1/4","1/8","1/6"][tidx]
        coor_w = dft_mat @ coor_dat
        if cs == "-":
            cutoff_w = 1
            msk = np.abs(wlist) <= cutoff_w
            tot_weight = np.sum(np.abs(np.real(coor_w[msk,0])))* (wlist[1]-wlist[0])
        renormalize_c.append(tot_weight)
        ax.plot(wlist,np.abs(np.real(coor_w[:,0])) / tot_weight,label=labels[tidx],linestyle=["-","--"][j],color = palette_phi[color_idx[tidx]])
        # ax[1,0].plot(wlist,np.abs(np.real(coor_w[:,0])),label=fr"{cs},{fluxsq}",linestyle=["-","--"][j])

        # ax[0,1].plot(wlist,np.abs(np.real(coor_w[:,0])) / tot_weight)
for (j,cs) in enumerate(["+"]):
    for (this_dat,dir_graviton_dat,para_to_dirname,eta,tidx) in zip([this_dat_14,this_dat_16,this_dat_18],[dir_graviton_dat_14,dir_graviton_dat_16,dir_graviton_dat_18],[para_to_dirname_14,para_to_dirname_16,para_to_dirname_18],0.16*np.array([0.25,1/6,1/8]),[0,1,2]):
        # eta = 0.08
        V = this_dat[2]
        dir_para = os.path.join(dir_graviton_dat,para_to_dirname(*this_dat))
        dir_tdvp = os.path.join(dir_para,f"Opm_NNN_chiral{cs}2_D{mpsD}_NNNN_ABsub")
        coor_dat = read_csv_juliaim(os.path.join(dir_tdvp,f"geo_coor_D{mpsD}.csv"))
        back_ground = read_csv_juliaim(os.path.join(dir_tdvp,f"geo_no_coor.csv"))
        coor_dat = coor_dat - back_ground
        Tlist = np.linspace(0,100,2001,endpoint=True)
        Tlist = Tlist[:coor_dat.shape[0]]
        # eta = 0.05
        wlist = np.arange(0,2,0.001)
        dft_mat = np.exp(1j * np.outer(wlist, Tlist))
        # coor_dat = coor_dat * np.exp(-eta * Tlist)
        coor_dat = coor_dat* np.exp(-eta * Tlist)[:,np.newaxis]
        coor_dat = coor_dat #- np.mean(coor_dat)
        fluxsq = ["1/4","1/8","1/6"][tidx]
        coor_w = dft_mat @ coor_dat

        ax.plot(wlist,np.abs(np.real(coor_w[:,0])) / renormalize_c[tidx],linestyle=["--"][j],color = palette_phi[color_idx[tidx]])
        # ax[1,0].plot(wlist,np.abs(np.real(coor_w[:,0])),label=fr"{cs},{fluxsq}",linestyle=["-","--"][j])

        # ax[0,1].plot(wlist,np.abs(np.real(coor_w[:,0])) / tot_weight)
props = dict(boxstyle='round', facecolor='w', alpha=1)
ax.text(0.6,8,"MPS",bbox=props,fontsize=25)
ax.hlines(0,0,2,colors='gray',linestyles='-',label=fr"${{I}}_{{nn}}^{{-}}$")
ax.hlines(0,0,2,colors='gray',linestyles='--',label=fr"${{I}}_{{nn}}^{{+}}$")

ax.set_xlim(-0.05,2.05)
ax.set_ylim(-0.5,15.5)
ax.set_xlabel("$\omega$")
ax.set_ylabel(fr"${{I}}_{{nn}}^{{\sigma}}(\omega)$")
handles, labels = ax.get_legend_handles_labels()
by_label = dict(zip(labels, handles))
ax.legend()
fig.savefig(os.path.join(dir_fig,"nphi_operator_scaling_mps.pdf"))
# ax.text(0.02, 0.95, "(c)", transform=ax.transAxes, va='top', ha='left')
# ax.text(0.5, 0.5, fr"$R = 0$", transform=ax.transAxes, va='top', ha='left')
