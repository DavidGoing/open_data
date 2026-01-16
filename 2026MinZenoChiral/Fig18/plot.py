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
thisdat =  (24, 3, 0.71, 2400)
dir_para = os.path.join(dir_master,para_to_dirname(*thisdat))
mpsD = 200
fig,ax=plt.subplots(1,2, #1 row 2 columns
                    figsize=(12,6),  #12 widht for single column, 6 height for each panel
                    layout="constrained"
                   )
color_list =['#074166',  '#CC011F']

for mpsD in [300]:
    for (j,Ttrunc) in enumerate([80,100]):
        for (idx,cs) in enumerate(["-","+"]):

            dir_tdvp = os.path.join(dir_para,f"Opm_NNN_chiral{cs}2_D{mpsD}_ABsub")
            coor_dat = read_csv_juliaim(os.path.join(dir_tdvp,f"geo_coor_D{mpsD}.csv"))
            back_ground = read_csv_juliaim(os.path.join(dir_tdvp,f"geo_no_coor.csv"))
            coor_dat = coor_dat - back_ground
            Tlist = np.linspace(0,100,2001,endpoint=True)
            mskT = np.abs(Tlist) <= Ttrunc
            
            Tlist = Tlist[mskT]
            coor_dat = coor_dat[mskT,:]

            eta = 0.01
            wlist = np.arange(0,10,1/Tlist[-1])

            dft_mat = np.exp(1j * np.outer(wlist+eta*1j, Tlist))
            coor_w = dft_mat @ coor_dat
            if j == 1:
                ax[1].plot(Tlist,np.abs(coor_dat[:,0]*np.exp(-eta*Tlist)),label=fr"${cs}, |\bar{{I}}_{{nn}}^{cs} (t)|e^{{-\eta t}}$",linestyle = ["-","--"][idx],c = color_list[j])

                ax[1].plot(Tlist,np.abs(coor_dat[:,0]),label=fr"${cs}, |\bar{{I}}_{{nn}}^{cs} (t)|$",linestyle = ["-","--"][idx],c = color_list[0])

            if cs == "-":
                cutoff_w = 2.0
                msk = np.abs(wlist) <= cutoff_w
                tot_weight = np.sum(np.abs(np.real(coor_w[msk,0])))* (wlist[1]-wlist[0])
            
            ax[0].plot(wlist,np.abs(np.real(coor_w[:,0])) / tot_weight,label=fr"{cs}, T = {Ttrunc}",linestyle = ["-","--"][idx],c = color_list[j])
    ax[0].set_xlim(0,2)
    # ax[0].set_ylim(0,6)
    ax[0].set_xlabel("$\omega$")
    ax[0].set_ylabel(fr"$|\bar{{I}}_{{nn}}^\pm (\omega)|$")
    ax[0].legend()
    ax[1].legend()
    ax[1].set_xlabel("$t$")
    ax[1].set_ylabel(fr"$|\bar{{I}}_{{nn}}^\pm| $")
ax[0].text(0.02, 0.95, "(a)", transform=ax[0].transAxes, va='top', ha='left')
ax[1].text(0.07, 0.95, "(b)", transform=ax[1].transAxes, va='top', ha='left')
fig.savefig(os.path.join(dir_fig,"SI_tdvp_Evolutionlength_convergence.pdf"))