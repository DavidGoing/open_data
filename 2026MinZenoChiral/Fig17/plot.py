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


mpsD = 200
fig,ax=plt.subplots(2,2, #1 row 2 columns
                    figsize=(12,12),  #12 widht for single column, 6 height for each panel
                    layout="constrained"
                   )
color_list =['#074166', '#8CC5BE', '#CC011F', '#FADADD']
for (j,Lx) in enumerate([20,24,28]):
    for (idx,cs) in enumerate(["-","+"]):
    
        mpsD = 300
        thisdat =  (Lx, 3, 1, 2400)
        dir_para = os.path.join(dir_master,para_to_dirname(*thisdat))
        dir_tdvp = os.path.join(dir_para,f"Opm_NNN_chiral{cs}2_D{mpsD}_ABsub")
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

        ax[0,idx].plot(wlist,np.abs(np.real(coor_w[:,0])) / tot_weight,label=f"$L_{{x}}={Lx}$")
        # ax[0,idx].plot(wlist,np.abs(np.real(coor_w[:,0]))/Lx,label=f"$L_{{x}}={Lx}$")

        ax[0,idx].set_xlim(0,2)
        ax[0,idx].set_ylim(0,6)
        ax[0,idx].set_xlabel("$\omega$")
        ax[0,idx].set_ylabel(fr"$|\bar{{I}}_{{nn}}^{cs}(\omega)|$")
        ax[0,idx].legend()
ax[0,0].text(0.02, 0.95, "(a)", transform=ax[0,0].transAxes, va='top', ha='left')
ax[0,1].text(0.02, 0.95, "(b)", transform=ax[0,1].transAxes, va='top', ha='left')

for (j,Ly) in enumerate([3,4]):
    for (idx,cs) in enumerate(["-","+"]):
        mpsD = [300,300][j]
        thisdat =  (24, Ly, 1, 2400)
        Lx = thisdat[0]

        dir_para = os.path.join(dir_master,para_to_dirname(*thisdat))
        dir_tdvp = os.path.join(dir_para,f"Opm_NNN_chiral{cs}2_D{mpsD}_ABsub")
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
            tot_weight =  np.sum(np.abs(np.real(coor_w[msk,0])))* (wlist[1]-wlist[0])

        ax[1,idx].plot(wlist,np.abs(np.real(coor_w[:,0])) / tot_weight,label=f"$L_{{y}}={Ly},L_{{x}} = {Lx}$")
        # ax[1,idx].plot(wlist,np.abs(np.real(coor_w[:,0])) ,label=f"$L_{{y}}={Ly},L_{{x}} = {Lx}$")

        ax[1,idx].set_xlim(0,2)
        ax[1,idx].set_ylim(0,6)
        ax[1,idx].set_xlabel("$\omega$")
        ax[1,idx].set_ylabel(fr"$|\bar{{I}}_{{nn}}^{cs}(\omega)|$")
        ax[1,idx].legend()

for (j,Ly) in enumerate([4]):
    for (idx,cs) in enumerate(["-","+"]):
        mpsD = 300
        thisdat =  (30, Ly, 1, 2400)
        Lx = thisdat[0]
        dir_para = os.path.join(dir_master,para_to_dirname(*thisdat))
        dir_tdvp = os.path.join(dir_para,f"Opm_NNN_chiral{cs}2_D{mpsD}_ABsub")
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
            tot_weight =  np.sum(np.abs(np.real(coor_w[msk,0])))* (wlist[1]-wlist[0])

        ax[1,idx].plot(wlist,np.abs(np.real(coor_w[:,0])) / tot_weight,label=f"$L_{{y}}={Ly},L_{{x}} = {Lx}$")
        # ax[1,idx].plot(wlist,np.abs(np.real(coor_w[:,0])),label=f"$L_{{y}}={Ly},L_{{x}} = {Lx}$")
        ax[1,idx].set_xlim(0,2)
        ax[1,idx].set_ylim(0,6)
        ax[1,idx].set_xlabel("$energy$")
        ax[1,idx].set_ylabel(fr"$|\bar{{I}}_{{nn}}^{cs}(\omega)|$")
        ax[1,idx].legend()
ax[1,0].text(0.02, 0.95, "(c)", transform=ax[1,0].transAxes, va='top', ha='left')
ax[1,1].text(0.02, 0.95, "(d)", transform=ax[1,1].transAxes, va='top', ha='left')

fig.savefig(os.path.join(dir_fig,"SI_finite_size_scaling.pdf"))