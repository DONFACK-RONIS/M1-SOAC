
# go to $HOME directory
cd /home/etudiant/M1-SOAC/
# copy tgz archve file for update
scp ~/.ssh/id_rsa_croco ens@croco.aero.obs-mip.fr:maj1-2025.tgz .
# extract archive in $HOME directory
tar xvfz maj1-2025.tgz
# set PATH
export PATH=/home/etudiant/M1-SOAC/softs/bin:$PATH
export LD_LIBRARY_PATH=/home/etudiant/M1-SOAC/softs/lib64/:/home/etudiant/M1-SOAC/softs/lib:$LD_LIBRARY_PATH
# set PATH in ~/.bashrc
echo 'PATH=/home/etudiant/M1-SOAC/softs/bin:$PATH' >> ~/.bashrc
echo 'LD_LIBRARY_PATH=/home/etudiant/M1-SOAC/softs/lib64/:/home/etudiant/M1-SOAC/softs/lib:$LD_LIBRARY_PATH' >> ~/.bashrc
cd -


