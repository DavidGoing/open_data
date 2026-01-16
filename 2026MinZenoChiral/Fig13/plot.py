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
dir_single_particle = os.path.join(os.getcwd(),"fig","2026-01-07")
fig,ax=plt.subplots(2,2, #1 row 2 columns
                    figsize=(12,12),  #12 widht for single column, 6 height for each panel
                    layout="constrained"
                   )
R_w_e = read_csv_juliare(os.path.join(dir_single_particle,"band_width_gap_vs_R_4site.csv"))
ax[0,0].plot(R_w_e[:,0],R_w_e[:,1],label="W",c="C0")
ax[0,0].plot(R_w_e[:,0],R_w_e[:,2],label=fr"$\Delta E$",c="C1")
ax[0,0].legend(loc="upper right")
ax[0,0].set_xlabel(r"$R$")
ax[0,0].set_ylabel(r"$\omega$")
ax[0,0].set_xlim(0,1)
ax[0,0].set_ylim(0,2.2)
# ax[0,0].text(0.02, 0.95, "(a)", transform=ax[0,0].transAxes, va='top', ha='left')

n_lines = 3
cmap = matplotlib.colormaps['copper']# Take colors at regular intervals spanning the colormap.
colors = cmap(np.linspace(0, 1, n_lines))

bc_dat = read_csv_juliare(os.path.join(dir_single_particle,"berry_curvature_R.csv"))
high_sym_tickpos = [0.0,0.4142135623730968,0.7071067811865483,1.0]
high_sym_ticklabel = [r"$\Gamma$",r"$M$",r"$X$",r"$\Gamma$"]
Rinfo = ["0","0.5","1"]
for i in range(3):
    ax[0,1].plot(bc_dat[:,0],bc_dat[:,i+1]*5.8156608127087255/0.726957601588568,label=fr"$R={Rinfo[i]}$",c=colors[i])
    print(np.max(np.abs(bc_dat[:,i+1])))
ax[0,1].legend(loc="upper left")
ax[0,1].set_xticks(high_sym_tickpos,high_sym_ticklabel)
ax[0,1].set_ylabel(r"$\mathcal{B}$")
# ax[0,1].text(0.02, 0.95, "(b)", transform=ax[0,1].transAxes, va='top', ha='left')



n_lines = 3
cmap = matplotlib.colormaps['viridis']# Take colors at regular intervals spanning the colormap.
colors = cmap(np.linspace(0, 1, n_lines+1))
dir_graviton_dat = os.path.join(os.getcwd(),"hard_data_4site","Dorder_1div3")
def para_to_dirname(Lx,Ly,V,R,dirD):
    return f"Lx{Lx}Ly{Ly}V{V:.2f}R{R:.2f}D{dirD}_right"
for (i,V) in enumerate([0.5,1,2]):
    for (j,cs) in enumerate(["-","+"]):
        mpsD = 300
        dir_para = os.path.join(dir_graviton_dat,para_to_dirname(24,6,V*np.sqrt(2),1,600))
        dir_tdvp = os.path.join(dir_para,f"Opm_NNN_chiral{cs}2_D{mpsD}_NNNN_ABsub")
        coor_dat = read_csv_juliaim(os.path.join(dir_tdvp,f"geo_coor_D{mpsD}.csv"))
        back_ground = read_csv_juliaim(os.path.join(dir_tdvp,f"geo_no_coor.csv"))
        coor_dat = coor_dat - back_ground
        Tlist = np.linspace(0,100,2001,endpoint=True)
        Tlist = Tlist[:coor_dat.shape[0]]
        eta = 0.05
        wlist = np.arange(0,10,1/Tlist[-1])
        dft_mat = np.exp(1j * np.outer(wlist+eta*1j, Tlist))
        coor_w = dft_mat @ coor_dat
        if cs == "-":
            cutoff_w = 2.0
            msk = np.abs(wlist) <= cutoff_w
            tot_weight = np.sum(np.abs(np.real(coor_w[msk,0])))* (wlist[1]-wlist[0])
            # tot_weight = 1

        ax[1,0].plot(wlist,np.abs(np.real(coor_w[:,0])) / tot_weight,label=fr"V={V}",linestyle=["-","--"][j],c=colors[i])
ax[1,0].set_xlim(0,2)
ax[1,0].set_ylim(0,6)
ax[1,0].set_xlabel("$\omega$")
ax[1,0].set_ylabel(fr"$|\bar{{I}}_{{nn}}^{{\pm}}(\omega)|$")
handles, labels = ax[1,0].get_legend_handles_labels()
by_label = dict(zip(labels, handles))
ax[1,0].legend(by_label.values(), by_label.keys())
# ax[1,0].text(0.02, 0.95, "(c)", transform=ax[1,0].transAxes, va='top', ha='left')
ax[1,0].text(0.5, 0.5, fr"$R = 0, HH^*$", transform=ax[1,0].transAxes, va='top', ha='left',fontsize=30)


n_lines = 3
cmap = matplotlib.colormaps['viridis']# Take colors at regular intervals spanning the colormap.
colors = cmap(np.linspace(0, 1, n_lines+1))
dir_graviton_dat = os.path.join(os.getcwd(),"hard_data_4site","Dorder_1div3_CBlim_gaugehof")
def para_to_dirname(Lx,Ly,V,dirD):
    return f"Lx{Lx}Ly{Ly}V{V:.2f}RCBlimD{dirD}_new"
mpsDlist = [300,300,200]
for (i,V) in enumerate([0.5,1,2]):
    for (j,cs) in enumerate(["-","+"]):
        dir_para = os.path.join(dir_graviton_dat,para_to_dirname(24,3,V,2400))
        dir_tdvp = os.path.join(dir_para,f"Opm_NNN_chiral{cs}2_D{mpsDlist[i]}_ABsub")
        coor_dat = read_csv_juliaim(os.path.join(dir_tdvp,f"geo_coor_D{mpsDlist[i]}.csv"))
        back_ground = read_csv_juliaim(os.path.join(dir_tdvp,f"geo_no_coor.csv"))
        coor_dat = coor_dat - back_ground
        Tlist = np.linspace(0,100,2001,endpoint=True)
        Tlist = Tlist[:coor_dat.shape[0]]
        eta = 0.05
        wlist = np.arange(0,10,1/Tlist[-1])
        dft_mat = np.exp(1j * np.outer(wlist+eta*1j, Tlist))
        coor_w = dft_mat @ coor_dat
        if cs == "-":
            cutoff_w = 2.0
            msk = np.abs(wlist) <= cutoff_w
            tot_weight = np.sum(np.abs(np.real(coor_w[msk,0])))* (wlist[1]-wlist[0])
            # tot_weight = 1

        ax[1,1].plot(wlist,np.abs(np.real(coor_w[:,0])) / tot_weight,label=fr"V={V}",linestyle=["-","--"][j],c=colors[i])
ax[1,1].set_xlim(0,2)
ax[1,1].set_ylim(0,6)
ax[1,1].set_xlabel("$\omega$")
ax[1,1].set_ylabel(fr"$|\bar{{I}}_{{nn}}^{{\pm}}(\omega)|$")
handles, labels = ax[1,1].get_legend_handles_labels()
by_label = dict(zip(labels, handles))
ax[1,1].legend(by_label.values(), by_label.keys())
# ax[1,1].text(0.02, 0.95, "(d)", transform=ax[1,1].transAxes, va='top', ha='left')
ax[1,1].text(0.5, 0.5, fr"$R = 1, CB$", transform=ax[1,1].transAxes, va='top', ha='left',fontsize=30)

fig.savefig(os.path.join(dir_fig,"SI_1_4_flux.pdf"))
