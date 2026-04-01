import sys
from pathlib import Path
import paramiko
import os
import subprocess

from PyQt6.QtWidgets import (QApplication, QMainWindow,QFileDialog,QInputDialog,
                             QTreeWidgetItem,QHeaderView,QAbstractItemView,
                             QMenu,QWidget,QStatusBar)

from PyQt6.QtGui import (QFileSystemModel,QGuiApplication,QPixmap,QCloseEvent)
from PyQt6.QtCore import QDir,Qt
from PyQt6_Imidazolium import Ui_MainWindow

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.rdmolfiles import MolToXYZFile
from rdkit.Chem import rdDetermineBonds
from rdkit.Chem import Draw
from rdkit.Chem import rdDepictor
from rdkit.Chem import rdMolTransforms
from rdkit.Chem import rdDetermineBonds

#sys.path.append('/home/bulou/ownCloud/code/site-packages/')
from HBPy.Molecule.Crystal import Crystal
#from bulou.Crystal import Crystal
from HBPy.PandasModel.pandasmodel import PandasModel

from HBPy.Molecule.molecule_session import MoleculeSession
from HBPy.SessionViewer.HBPy_Session_Widgets import Ui_MoleculeManager

import pandas as pd


import py3Dmol
from PyQt6.QtWebEngineWidgets import QWebEngineView



from datetime import datetime

import logging
# Configuration du logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

# ============================================================================================
# CONSTANTES DE CONFIGURATION
# ============================================================================================
# Écran par défaut

class Config:
    DEFAULT_SCREEN_INDEX = 0  # Écran secondaire si disponible
    #

# ─────────────────────────────────────────────────────────────────────────────
# Fenêtre secondaire qui contient le MoleculeViewer
# ─────────────────────────────────────────────────────────────────────────────

class MoleculeManagerWindow(QMainWindow):
    """
    Fenêtre externe dédiée au MoleculeViewerWidget.
    Elle informe la fenêtre principale quand elle est fermée via
    le callback on_close_callback, afin de resynchroniser le bouton.
    """

    def __init__(self, on_close_callback, parent=None):
        super().__init__(parent)
        #self.setupUi(self)          # ← construit ET affiche tous les widgets

        self.setWindowTitle("Molecule Manager")
        #self.resize(1200, 750)
        self.on_close_callback = on_close_callback

        # ── Widget central ────────────────────────────────────────────────
        self.MoleculeManager = Ui_MoleculeManager()

        self.setStyleSheet("QMainWindow { background-color: #1e2127; }")

    def closeEvent(self, event: QCloseEvent):
        """Notifie la fenêtre principale que cette fenêtre a été fermée."""
        self.on_close_callback()
        super().closeEvent(event)


class MainApp(QMainWindow,Ui_MainWindow):
    def __init__(self):
        super().__init__()
        self.setupUi(self)

        self.local_path="./"
        self.hpc_dir = "/home2020/home/ipcms/bulou/workdir/Imidazolium"
        # Option A: mot de passe
        # password = "password"
        # Option B (recommandée): clé privée
        self.key_filename = str(Path.home() / ".ssh" / "id_rsa")
        self.server = "hpc-login.u-strasbg.fr" # ou "cluster.univ.fr"
        self.login = "bulou"
        self.molecule=None
        self.session=MoleculeSession()

        self.atom_model=None
        
        #self.WD_Py3Dmol = QWebEngineView()

        self.WD_molecule_manager=MoleculeManagerWindow(on_close_callback=self._on_viewer_window_closed,
                                                       parent=None)
        self.WD_Btn_molecule_manager.clicked.connect(self._toggle_viewer_window)
        
        self.WD_Btn_load_model.clicked.connect(lambda: self.load_model())
        self.WD_Btn_save_model.clicked.connect(self.save_model)
        self.WD_Btn_optimize_model.clicked.connect(self.optimize_model)
        self.WD_Btn_smile_to_xyz.clicked.connect(self.build_from_smile)
        self.WD_Btn_xyz_to_smile.clicked.connect(self.build_from_3D)
        self.WD_Btn_alkyl_builder.clicked.connect(self.regenerer_propre)
        self.WD_Btn_alkyl_redresser.clicked.connect(self.redresser_chaine)
        self.WD_Btn_hpc.clicked.connect(self.hpc)
        self.update_local_tree()
        
        self.hpc_tree.itemDoubleClicked.connect(self.download_file)
        #self.local_tree.doubleClicked.connect(self.upload_file)

        # Activer la politique du menu contextuel personnalisé
        self.local_tree.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        
        # Connecter le signal du clic droit à ta nouvelle fonction
        self.local_tree.customContextMenuRequested.connect(self.ouvrir_menu_local)
    def _toggle_viewer_window(self):
        """Ouvre la fenêtre si elle est cachée, la ferme sinon."""
        if self.WD_molecule_manager.isVisible():
            self.WD_molecule_manager.hide()
            #self._set_state_closed()
        else:
            self.WD_molecule_manager.show()
            self.WD_molecule_manager.raise_()      # passer au premier plan
            self.WD_molecule_manager.activateWindow()
            #self._set_state_open()
    def _on_viewer_window_closed(self):
        """Appelé par DatViewerWindow.closeEvent (croix OS)."""
        self._set_state_closed()
    def _set_state_closed(self):
        pass
    def redresser_chaine(self):
        # 1. Demander à l'utilisateur de saisir les indices de la chaîne
        texte_indices, ok = QInputDialog.getText(
            self,
            "Redresser une chaîne",
            "Entrez les numéros des carbones de la chaîne (ex: 5,6,7,8,9,10...) :"
        )

        if not ok or not texte_indices:
            return # L'utilisateur a cliqué sur Annuler

        # 2. Nettoyer le texte et convertir en liste de nombres
        try:
            # Note : On suppose ici que tu as repéré les indices depuis 0 
            # (comme c'est souvent le cas en Python et dans les fichiers XYZ)
            indices = [int(i.strip()) for i in texte_indices.split(',')]
        except ValueError:
            print("Erreur : Veuillez n'entrer que des nombres séparés par des virgules.")
            return

        if len(indices) < 4:
            print("Erreur : Il faut au moins 4 atomes pour définir un angle de torsion (dièdre) !")
            return

        # 3. Charger la molécule depuis le fichier actuel
        # self.filename contient le dernier fichier chargé (ex: xtbopt.xyz ou tmp.xyz)
        try:
            mol = Chem.MolFromXYZFile(self.filename)
            
            # Indispensable : RDKit a besoin des liaisons pour pouvoir faire tourner les atomes
            charge_actuelle = int(self.WD_LE_charge.text()) if self.WD_LE_charge.text() else 0
            rdDetermineBonds.DetermineBonds(mol, charge=charge_actuelle)
        except Exception as e:
            print(f"Erreur lors de la lecture de la molécule : {e}")
            return

        # 4. Appliquer la transformation à 180° (Conformation trans / zig-zag)
        conformer = mol.GetConformer()
        for i in range(len(indices) - 3):
            a1 = indices[i]
            a2 = indices[i+1]
            a3 = indices[i+2]
            a4 = indices[i+3]
            
            # Force l'angle dièdre entre ces 4 atomes à 180 degrés
            rdMolTransforms.SetDihedralDeg(conformer, a1, a2, a3, a4, 180.0)

        # 5. Sauvegarder la nouvelle géométrie redressée
        nouveau_fichier = "chaine_redressee.xyz"
        Chem.rdmolfiles.MolToXYZFile(mol, nouveau_fichier)

        # 6. Recharger la vue 3D automatiquement dans l'interface !
        print(f"Chaîne redressée avec succès ! Sauvegardé dans {nouveau_fichier}")
        self.load_model(filename=nouveau_fichier)
    # def regenerer_propre(self):
    #     smiles = self.WD_LE_smile.text()
    #     if not smiles:
    #         print("SMILES introuvable")
    #         return
        
    #     # On crée la molécule parfaite avec tous ses H
    #     mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    
    #     # On génère une belle 3D avec les chaînes alkyles étendues par défaut
    #     params = AllChem.ETKDGv3()
    #     params.randomSeed = 42
    #     AllChem.EmbedMolecule(mol, params)
    
    #     # On sauvegarde et on met à jour la vue
    #     Chem.rdmolfiles.MolToXYZFile(mol, "mol_propre.xyz")
    #     self.load_model("mol_propre.xyz")


    def regenerer_propre(self):
        smiles = self.WD_LE_smile.text()
        if not smiles:
            print("SMILES introuvable")
            return
        
        # 1. On crée la molécule parfaite avec tous ses H
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    
        # 2. On génère la 3D de base (qui risque d'être tordue)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        AllChem.EmbedMolecule(mol, params)
    
        # 3. LE SECRET : Forcer les carbones aliphatiques à s'aligner
        conformer = mol.GetConformer()
        
        # On isole uniquement les carbones qui ne font pas partie d'un cycle (ta chaîne)
        carbones_chaine = [atom.GetIdx() for atom in mol.GetAtoms() 
                           if atom.GetSymbol() == 'C' and not atom.IsInRing()]
    
        # On impose un angle dièdre de 180° (trans) pour chaque groupe de 4 carbones
        for i in range(len(carbones_chaine) - 3):
            c1 = carbones_chaine[i]
            c2 = carbones_chaine[i+1]
            c3 = carbones_chaine[i+2]
            c4 = carbones_chaine[i+3]
            try:
                rdMolTransforms.SetDihedralDeg(conformer, c1, c2, c3, c4, 180.0)
            except ValueError:
                pass # Ignore poliment si les atomes ne sont pas directement liés

        # 4. On détend la molécule (Force Field MMFF) pour optimiser les liaisons C-H
        # sans casser notre beau zig-zag tout neuf !
        AllChem.MMFFOptimizeMolecule(mol)

        # 5. On sauvegarde et on met à jour la vue
        Chem.rdmolfiles.MolToXYZFile(mol, "mol_propre.xyz")
        self.load_model("mol_propre.xyz")
    
    def ouvrir_menu_local(self, position):
        # 1. Récupérer l'élément cliqué grâce à la position de la souris
        index = self.local_tree.indexAt(position)
        
        # Si on a cliqué dans le vide (pas sur un fichier), on annule
        if not index.isValid():
            return
            
        # On récupère les infos du fichier cliqué
        nom_fichier = self.modele_fichier.fileName(index)
        chemin_fichier = self.modele_fichier.filePath(index)
        
        # On ignore si c'est un dossier (optionnel, selon tes besoins)
        if self.modele_fichier.isDir(index):
            return

        # 2. Création du menu visuel
        menu = QMenu(self)
        
        # 3. Ajout des actions (Tu peux mettre des emojis pour faire joli !)
        action_upload = menu.addAction("📤 Envoyer vers le HPC")
        
        # Action intelligente : n'apparaît que si c'est un fichier XYZ
        action_charger = None
        if nom_fichier.endswith('.xyz'):
            action_charger = menu.addAction("🧪 Charger cette molécule")
            
        menu.addSeparator() # Une ligne de séparation esthétique
        action_supprimer = menu.addAction("❌ Supprimer le fichier")
        
        # 4. Afficher le menu exactement là où se trouve la souris
        # (mapToGlobal convertit les coordonnées locales de l'arbre en coordonnées de l'écran)
        action_choisie = menu.exec(self.local_tree.viewport().mapToGlobal(position))
        
        # 5. Lancer la bonne fonction selon ce que l'utilisateur a cliqué
        if action_choisie == action_upload:
            self.upload_file(index)
            
        elif action_charger and action_choisie == action_charger:
            # Tu as déjà une fonction load_model qui accepte un filename !
            self.load_model(filename=chemin_fichier)
            
        elif action_choisie == action_supprimer:
            # Code pour supprimer (avec confirmation c'est mieux !)
            print(f"Fichier {nom_fichier} supprimé.")
            # os.remove(chemin_fichier)
        
    def optimize_model(self):
        print(f"Running xTB...")
        # 2. Lancer xTB en ligne de commande (Optimisation + Charge +1)
        # --opt : optimisation de géométrie
        # --chrg 1 : spécifie que c'est un cation
        print("Lancement de xTB...")
        self.save_model(prefix="tmp",fmt='xyz')
        subprocess.run(["xtb", "tmp.xyz", "--opt", "--chrg", self.WD_LE_charge.text()])
        self.load_model(filename="xtbopt.xyz")
    def build_from_3D(self):
        self.WD_LE_prefix.setText("smile")
        self.save_model(prefix="smile",fmt='xyz')
        # 1. Sous-traiter à Open Babel via un processus externe
        try:
            resultat = subprocess.run(
                ['python3', 'get_smiles.py', "smile.xyz"],
                capture_output=True, text=True, check=True
            )
            smiles_genere = resultat.stdout.strip()
            
            if not smiles_genere or "Erreur" in smiles_genere:
                print("Échec de la conversion Open Babel.")
                return
                
            print(f"SMILES récupéré : {smiles_genere}")
            self.WD_LE_smile.setText(smiles_genere)
            
        except Exception as e:
            print(f"Erreur d'exécution : {e}")
            return
        mol = Chem.MolFromSmiles(smiles_genere)
        if mol is not None:
            # 1. On dit à RDKit d'utiliser le nouveau moteur de dessin (très performant pour les chaînes)
            rdDepictor.SetPreferCoordGen(True)

            # 2. On recalcule les coordonnées 2D de la molécule pour appliquer ce nouveau style
            rdDepictor.Compute2DCoords(mol)
            # On s'assure qu'il n'y a pas d'hydrogènes explicites pour le dessin
            mol_sans_H = Chem.RemoveHs(mol)
            
            # Génération de l'image
            img = Draw.MolToImage(mol_sans_H)
            
            # ... Ajoute ici tes instructions ImageQt / QPixmap pour afficher l'image ...
            # 2. Conversion PIL -> PyQt6
            qim = ImageQt(img)
            pixmap = QPixmap.fromImage(qim)
            # 3. Affichage dans le conteneur QLabel self.WD_img
            self.WD_img.setPixmap(pixmap)
            # Optionnel mais recommandé : force l'image à ne pas déborder du label
            self.WD_img.setScaledContents(True)

            # self.Label_Vue2D.setPixmap(...)
        else:
            print("Erreur : RDKit n'a pas pu interpréter le SMILES généré.")


            
    def build_from_smile(self):
        mol = Chem.AddHs(Chem.MolFromSmiles(self.WD_LE_smile.text()))
        AllChem.EmbedMolecule(mol, randomSeed=1)

        #print(100*"-")
        #print(dir(mol))
        #print(100*"-")
        #print(dir(mol.GetAtoms()))
        #print(100*"-")
        #print(mol.GetAtoms().__getattribute__())
        #print(100*"-")
        
        mol2=AllChem.MMFFOptimizeMolecule(mol)


        img = Draw.MolToImage(mol)
        # 2. Conversion PIL -> PyQt6
        qim = ImageQt(img)
        pixmap = QPixmap.fromImage(qim)
        # 3. Affichage dans le conteneur QLabel self.WD_img
        self.WD_img.setPixmap(pixmap)
        # Optionnel mais recommandé : force l'image à ne pas déborder du label
        self.WD_img.setScaledContents(True)
        #img.show()
        MolToXYZFile(mol, "molecule.xyz")
        self.load_model(filename="molecule.xyz")
        self.WD_LE_prefix.setText("smile")


    def save_model(self,prefix="tmp",fmt="orca"):
        if fmt == 'xyz':
            f=open(prefix + '.xyz','w')
            f.write("%d\n\n"%(len(self.molecule.atoms)))
            for atom in self.molecule.atoms:
                f.write("%2s %12.6f %12.6f %12.6f\n"%(atom.elt,atom.q[0],atom.q[1],atom.q[2]))
            f.close()
        if fmt == "orca":
            f=open('tmp.inp','w')
            f.write(f"! CAM-B3LYP                  # CAM-B3LYP=Coulomb-Attenuating Method (CAM)\n")
            f.write(f"! def2-SVP\n")
            f.write(f"! D4                         # forces de van der Waals\n")
            f.write(f"! CPCM(Ethanol)              # modele de solvatation implicite. ORCA entoure la molécule d'un champ électrique\n")
            f.write(f"                             #    continu qui imite les propriétés diélectriques de l'éthanol (eps ~ 24.3).\n")
            f.write(f"! Opt   \n")
            f.write(f"! RIJCOSX def2/J                            # methode d'accelerartion propre a ORCA\n")
            f.write(f"%pal nprocs 4 end\n")
            f.write(f"*xyz 1 1                                # *<format> <charge totale> <multiplicité de spin (2S+1)>\n")
            for atom in self.molecule.atoms:
                f.write("%2s %12.6f %12.6f %12.6f\n"%(atom.elt,atom.q[0],atom.q[1],atom.q[2]))
            f.write(f"*\n")
            f.close()
        
    def upload_file(self, index):
        # 1. On récupère les infos depuis le QFileSystemModel grâce à l'index cliqué
        chemin_complet_local = self.modele_fichier.filePath(index)
        nom_fichier = self.modele_fichier.fileName(index)
    
        # Sécurité : on empêche l'envoi d'un dossier entier (sftp.put ne gère que les fichiers)
        if self.modele_fichier.isDir(index):
            print("Veuillez sélectionner un fichier, pas un dossier.")
            return

        # 2. Définir le chemin de destination (À ADAPTER)
        dossier_distant = self.hpc_dir
        # On utilise '/' car le serveur distant est sous Linux
        chemin_complet_distant = os.path.join(self.hpc_dir,nom_fichier)

        # 3. Connexion et envoi (Upload)
        hpc = paramiko.SSHClient()
        hpc.set_missing_host_key_policy(paramiko.AutoAddPolicy())
    
        try:
            print(f"Connexion au serveur pour envoyer {nom_fichier}...")
            # Remplacez par vos identifiants réels
            hpc.connect(self.server, username=self.login, key_filename=self.key_filename, timeout=10)        
        
            sftp = hpc.open_sftp()
        
            print(f"Envoi en cours vers : {chemin_complet_distant}")
        
            # La commande magique pour envoyer : sftp.put(local, distant)
            sftp.put(chemin_complet_local, chemin_complet_distant)
        
            print("Envoi terminé avec succès !")
            
            # (Optionnel) Rafraîchir l'arbre distant pour voir le fichier apparaître
            # self.update_hpc_tree()

        except Exception as e:
            print(f"Erreur lors de l'envoi : {e}")
        
        finally:
            if 'sftp' in locals():
                sftp.close()
            hpc.close()
    def download_file(self, item, colonne):
        # 1. On récupère le nom du fichier cliqué
        nom_fichier = item.text(0)
    
        # On ignore le téléchargement si c'est le nœud racine (le dossier parent)
        if nom_fichier.startswith("Dossier Distant"):
            return
    
        chemin_complet_distant = os.path.join(self.hpc_dir,nom_fichier)
        chemin_complet_local = os.path.join(self.local_path, nom_fichier)

        # 3. Connexion et téléchargement
        hpc = paramiko.SSHClient()
        hpc.set_missing_host_key_policy(paramiko.AutoAddPolicy())
        
        try:
            print(f"Connexion au serveur pour télécharger {nom_fichier}...")
            # Remplacez par vos identifiants réels ou utilisez votre clé SSH
            #client.connect(hostname="192.168.1.50", username="b, password="votre_mot_de_passe")
            hpc.connect(self.server, username=self.login, key_filename=self.key_filename, timeout=10)        
            sftp = hpc.open_sftp()
        
            print(f"Téléchargement de {chemin_complet_distant} vers: {chemin_complet_local}")
            # La commande magique pour télécharger : sftp.get(distant, local)
            sftp.get(chemin_complet_distant, chemin_complet_local)
            
            print("Téléchargement terminé avec succès !")
            
            # (Optionnel) Mettre à jour l'arbre local pour voir apparaître le nouveau fichier
            # self.update_local_tree()

        except Exception as e:
            print(f"Erreur lors du téléchargement : {e}")
        
        finally:
            if 'sftp' in locals():
                sftp.close()
            hpc.close()


        
    def load_model(self,filename=None):
        # on choisit le fichier *.xyz
        if not filename:
            filename, _ = QFileDialog.getOpenFileName(
                self,
                "Choisir un fichier",
                "",  # répertoire de départ ("" = courant)
                "Fichiers xyz (*.xyz);;Tous les fichiers (*)"
            )
            

        if not filename:
            return  # Sortir si vide
        else:
            # on regarde s'il y a un fichier out associé
            self.filename=filename
            prefix=self.filename.split(".")[0].split("/")[-1]
            logger.info(f"loading {self.filename} \n prefix={prefix}")
            self.WD_LE_prefix.setText(prefix)
            out=Path(os.path.join(self.local_path,prefix+".out"))
            # On vérifie spécifiquement si c'est un FICHIER qui existe
            if out.is_file():
                logger.info(f"Le fichier {out} existe et c'est bien un fichier !")

                try:
                    mot_cle="FINAL SINGLE POINT ENERGY"
                    # Lance la commande: grep "mot_cle" chemin_fichier
                    resultat = subprocess.run(
                        ["grep", mot_cle, out], 
                        capture_output=True, 
                        text=True, 
                        check=True
                    )
                    print(resultat.stdout.strip())
                    self.WD_TE_info.setText(resultat.stdout.strip())
                    mot_cle=" Total Charge           Charge"
                    # Lance la commande: grep "mot_cle" chemin_fichier
                    resultat = subprocess.run(
                        ["grep", mot_cle, out], 
                        capture_output=True, 
                        text=True, 
                        check=True
                    )
                    charge=resultat.stdout.strip().split()[-1]
                    self.WD_LE_charge.setText(charge)

                    

                    
                except subprocess.CalledProcessError:
                    print(f"{mot_cle} introuvable.")
            elif out.is_dir():
                print(f"{out} est un dossier, pas un fichier.")
            else:
                print(f"Le {out} fichier n'existe pas du tout.")
        if self.molecule is not None:
            logger.info("La molécule existe !")
            self.molecule=None
        if self.atom_model is not None:
            logger.info("atom_model existe !")
            self.atom_model=None


        self.molecule=Crystal()
        self.molecule.load_file(self.filename)
        self.molecule.MassCenter()
        self.molecule.get_element_distribution()
        self.molecule.get_structure()
        self.atom_model= PandasModel(pd.DataFrame())
        self.atom_model.setDataFrame(self.molecule.to_df())

        self.session.load(self.filename)
        for mol in self.session.molecules:
            logger.info(f"{mol.mol_id} {mol.name} {len(mol.molecule.atoms)}")
        
        self.WD_AtomList.setSortingEnabled(False)      
        self.WD_AtomList.setModel(self.atom_model)
        self.MoleculeViewer.set_molecule(self.molecule)
        self.WD_AtomList.setSortingEnabled(True)
        self.WD_AtomList.setAlternatingRowColors(True) 
        self.WD_AtomList.horizontalHeader().setStretchLastSection(True) 
        self.WD_AtomList.resizeColumnsToContents()                      
        self.WD_AtomList.setEditTriggers(                              
            QAbstractItemView.EditTrigger.DoubleClicked |  # Double-clic pour éditer
            QAbstractItemView.EditTrigger.SelectedClicked   # Ou clic sur sélection
        )
        self.atom_model.dataModified.connect(self.on_atom_data_modified)
        
        with open(self.filename, "r") as fichier:
            donnees_molecule = fichier.read()
        logger.info(f"donnees_molecule\n {donnees_molecule}")
        # 2. Créer la vue en lui passant les données brutes
        view = py3Dmol.view()
        view.addModel(donnees_molecule, "xyz") # Précisez le format (xyz, pdb, sdf...)
        
        # 3. Définir un style classique (boules et bâtonnets)
        view.setStyle({'stick': {}, 'sphere': {'scale': 0.3}})
        view.zoomTo()
        html_genere = view._make_html()

        # Injection dans le WebEngine créé dans Designer
        self.WD_Py3Dmol.setHtml(html_genere)
        print(html_genere)
    def on_atom_data_modified(self, field):
        """Appelée quand une cellule est modifiée"""
        logger.info(f"fonction on_atom_data_modified()")
        logger.info(f"{field['idx']},{field['row']},{field['col']},{field['val']}")
        logger.info(f"on_atom_data_modified(self, row, column_name, new_value):")
        if self.molecule is None:
            logger.info("No molecule defined")
            return

        if field['col']==1:
            self.molecule.atoms[field['idx']].elt=field['val']
        else:
            self.molecule.atoms[field['idx']].q[field['col']-1]=field['val']
        logger.info(f"molecule.atoms\n {self.molecule.atoms}")

        #for atm in self.molecule.atoms:
        #    print(atm.idx,atm.elt,atm.q)
        #print(self.atom_model._df)
        self.molecule.get_element_distribution()
        self.atom_model.setDataFrame(self.molecule.to_df())        
    def update_local_tree(self):
        # 1. Création du modèle "Système de fichiers"
        self.modele_fichier = QFileSystemModel()
    
        # 2. On indique au modèle de scanner ce dossier (indispensable)
        self.modele_fichier.setRootPath(self.local_path)
    
        # 3. On attache le modèle à votre QTreeView
        # (Remplacez 'arbre_local' par le nom de votre widget)
        self.local_tree.setModel(self.modele_fichier)
    
        # 4. TRÈS IMPORTANT : On dit à la vue de s'ouvrir spécifiquement sur ce dossier
        # Sinon, elle affichera la racine de tout votre disque dur (C:\ ou /)
        index_dossier = self.modele_fichier.index(self.local_path)
        self.local_tree.setRootIndex(index_dossier)
    
        # (Optionnel) Cacher certaines colonnes (Taille, Type, Date) pour ne garder que le nom
        # self.local_tree.setColumnHidden(1, True) # Cache la colonne "Taille"
        # self.local_tree.setColumnHidden(2, True) # Cache la colonne "Type"
        # self.local_tree.setColumnHidden(3, True) # Cache la colonne "Date"
        # Force la colonne 0 à toujours coller à la taille de son contenu
        self.local_tree.header().setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        # Optionnel : demander à la dernière colonne de prendre tout l'espace vide restant
        self.local_tree.header().setStretchLastSection(True)
    def hpc(self):

        # 1. Initialisation du client SSH
        hpc = paramiko.SSHClient()

        # Politique par défaut : accepter les clés des nouveaux serveurs (pratique en développement)
        hpc.set_missing_host_key_policy(paramiko.AutoAddPolicy())

        try:
            print(f"Tentative de connexion à {self.server}...")
        
            # 2. Connexion au serveur
            hpc.connect(self.server, username=self.login, key_filename=self.key_filename, timeout=10)
            print("Connexion SSH réussie !")
        
            # 3. Ouverture d'une session SFTP (spéciale pour les fichiers)
            sftp = hpc.open_sftp()
        
            # 4. Récupération de la liste des fichiers
            print(f"Lecture du dossier : {self.hpc_dir}\n")
            self.liste_fichiers = sftp.listdir(self.hpc_dir)
        
            # (Optionnel) Pour récupérer plus d'infos comme la taille ou les dates :
            self.attributs = sftp.listdir_attr(self.hpc_dir)
        
            for i,fichier in enumerate(self.liste_fichiers):
                logger.info(f"📄 {fichier} {self.attributs[i]}")
            
            #return liste_fichiers

        except paramiko.AuthenticationException:
            print("Erreur : Mot de passe ou utilisateur incorrect.")
        except Exception as e:
            print(f"Une erreur inattendue est survenue : {e}")
            
        finally:
            # 5. Fermeture propre (TRÈS IMPORTANT pour ne pas bloquer le serveur)
            # On vérifie d'abord si la variable sftp a bien été créée avant de la fermer
            if 'sftp' in locals():
                sftp.close()
                hpc.close()
                print("\nConnexions fermées.")
        self.update_hpc_tree()
                
    def update_hpc_tree(self):
        # 1. Désactiver temporairement le tri pendant qu'on remplit l'arbre 
        # (Sinon PyQt recalcule tout à chaque nouveau fichier, ce qui ralentit l'affichage)
        self.hpc_tree.setSortingEnabled(False)
        
        self.hpc_tree.clear()
        self.hpc_tree.setHeaderLabels(["Nom du fichier ou dossier","Date"])
        # 3. Création du nœud Parent (Le dossier principal / Le serveur)
        # On l'attache directement à l'arbre (self.ui.arbre_fichiers)
        root_node = QTreeWidgetItem(self.hpc_tree)
        root_node.setText(0, f"Dossier Distant ({self.hpc_dir})")
        # 4. Ajout des fichiers (les Enfants) sous le nœud racine
        for i,nom_fichier in enumerate(self.liste_fichiers):
            # On crée un nouvel item et on l'attache au noeud_racine
            enfant = QTreeWidgetItem(root_node)
        
            # Le '0' correspond à la première colonne de l'arbre
            enfant.setText(0, nom_fichier)
        
            # (Optionnel) Si vous savez que c'est un fichier ou un dossier, 
            # vous pouvez changer son icône ici.
            # Récupération de l'attribut correspondant via l'index 'i'
            attribut = self.attributs[i]
            # Récupération de la date de modification (en timestamp)
            timestamp = attribut.st_mtime
            # Conversion en texte lisible (ex: "25/10/2023 14:30")
            date_texte = datetime.fromtimestamp(timestamp).strftime('%d/%m/%Y %H:%M')
            
            # Colonne 1 : La date formatée
            enfant.setText(1, date_texte)
            
        # 5. Dérouler automatiquement le dossier racine pour voir les fichiers
        self.hpc_tree.expandItem(root_node)
        # 3. Activer le tri une fois que tout est chargé !
        self.hpc_tree.setSortingEnabled(True)
        # Optionnel : Forcer un tri par défaut (0 = Colonne 'Nom', Qt.SortOrder.AscendingOrder)
        self.hpc_tree.sortItems(1, Qt.SortOrder.DescendingOrder)
        
        # Optionnel mais très esthétique : forcer la première colonne à s'adapter
        # à la longueur des noms de fichiers pour ne pas cacher les dates
        #self.hpc_tree.resizeColumnToContents(0)
    
if __name__ == "__main__":
    app = QApplication(sys.argv)
    MainWindow = MainApp()


    # Positionnement sur l'écran
    screens = QGuiApplication.screens()
    screen_idx = Config.DEFAULT_SCREEN_INDEX
    
    # Sélection de l'écran
    if 0 <= screen_idx < len(screens):
        screen = screens[screen_idx]
    else:
        screen = app.primaryScreen()
        logger.warning(f"Écran {screen_idx} non disponible, utilisation de l'écran primaire")
    
    # Récupération de la géométrie
    screen_geometry = screen.availableGeometry()
    
    # Positionnement en haut à droite
    x = screen_geometry.right() - MainWindow.width()
    y = screen_geometry.top()
    MainWindow.move(x, y)

    
    MainWindow.show()
    sys.exit(app.exec())
