import sys
sys.setrecursionlimit(3000)
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio import Phylo, SeqIO
i = 0
j = 0
g = -2
def p(s,t,i,j):
 if s[i-1] == t[j-1]:
   return 1
 elif s[i-1] != t[j-1] :
   return -1
def arquivo(st,gene):
    alvo_tag = f"[gene={gene}]"
    for record in SeqIO.parse(st, "fasta"):
     if alvo_tag in record.description:
       return str(record.seq)
def entrada():
 g = -2
 p_1 = 1
 p_2 = -1
 return g,p_1,p_2
def similaridade(s,t,g) :
 m = len(s)
 n = len(t)
 matriz = [[0 for _ in range(n+1)] for _ in range(m+1)]
 for i in range(m+1):
  matriz[i][0] = i * g
 for j in range(n+1):
    matriz[0][j] = j * g
 for i in range(1,m+1):
    for j in range(1,n+1):
        matriz[i][j] = max(matriz[i-1][j] + g , matriz[i][j-1] + g, matriz[i-1][j-1] + p(s,t,i,j))
 return matriz
def alinha(s,t,i,j,m_sim,) :
 global g
 alinha_s = ""
 alinha_t = ""
 if i == 0 and j == 0:
  return alinha_s,alinha_t
 elif i > 0 and m_sim[i][j] == m_sim[i-1][j] + g :
     alinha_s,alinha_t = alinha(s,t,i - 1, j, m_sim)
     alinha_s += s[i-1]
     alinha_t += "-"
 elif i > 0 and j > 0 and m_sim[i][j] == m_sim[i - 1][j - 1] + p(s,t,i,j) :
     alinha_s,alinha_t = alinha(s,t,i-1,j-1,m_sim)
     alinha_s += s[i-1]
     alinha_t += t[j-1]
 elif j > 0 and m_sim[i][j] == m_sim[i][j-1] + g :
    alinha_s,alinha_t = alinha(s,t,i,j-1,m_sim)
    alinha_s += "-"
    alinha_t += t[j-1]
 return alinha_s,alinha_t
def comparacao_genes(s,w,t,y,z):
 lista_A = [s,w,t,y,z]
 global g
 matriz_A = [[0 for _ in range(5)] for _ in range(5)]
 soma = 0
 lista_B = []
 lista_C = [0,1,2,3,4]
 for i in range(0,5) :
  for j in range (0,5) :
    if i == j :
      continue
    else:
     matriz_A[i][j] = similaridade(lista_A[i], lista_A[j], g)[len(lista_A[i])][len(lista_A[j])]
     soma += matriz_A[i][j]
     if j == 4 :
      lista_B.append(soma)
      soma = 0
 index_A = lista_B.index(max(lista_B))
 lista_C.remove(index_A)
 m_sim = similaridade(lista_A[index_A], lista_A[lista_C[0]], g)
 alinha_w,alinha_s = alinha(lista_A[index_A],lista_A[lista_C[0]],len(lista_A[index_A]),len(lista_A[lista_C[0]]),m_sim)
 m_sim = similaridade(lista_A[index_A],lista_A[lista_C[1]], g)
 alinha_w1,alinha_t = alinha(lista_A[index_A],lista_A[lista_C[1]],len(lista_A[index_A]),len(lista_A[lista_C[1]]),m_sim)
 m_sim = similaridade(lista_A[index_A],lista_A[lista_C[2]], g)
 alinha_w2,alinha_y = alinha(lista_A[index_A],lista_A[lista_C[2]],len(lista_A[index_A]),len(lista_A[lista_C[2]]),m_sim)
 m_sim = similaridade(lista_A[index_A],lista_A[lista_C[3]], g)
 alinha_w3,alinha_z = alinha(lista_A[index_A],lista_A[lista_C[3]],len(lista_A[index_A]),len(lista_A[lista_C[3]]),m_sim)
 i = 0
 while i < max(len(alinha_w),len(alinha_w1),len(alinha_w2),len(alinha_w3)) :
  if ( i < len(alinha_w) and alinha_w[i] == "-" ) or (i < len(alinha_w1) and alinha_w1[i] == "-" ) or (i < len(alinha_w2) and alinha_w2[i] == "-") or (i < len(alinha_w3) and alinha_w3[i] == "-") :
   if i >= len(alinha_w) or alinha_w[i] != "-" :
     alinha_w = alinha_w[:i] + "-" + alinha_w[i:]
     alinha_s = alinha_s[:i] + "-" + alinha_s[i:]
   if i >= len(alinha_w1) or alinha_w1[i] != "-" :
    alinha_w1 = alinha_w1[:i] + "-" + alinha_w1[i:]
    alinha_t = alinha_t[:i] + "-" + alinha_t[i:]
   if i >= len(alinha_w2) or alinha_w2[i] != "-" :
     alinha_w2 = alinha_w2[:i] + "-" + alinha_w2[i:]
     alinha_y = alinha_y[:i] + "-" + alinha_y[i:]
   if i >= len(alinha_w3) or alinha_w3[i] != "-" :
    alinha_w3 = alinha_w3[:i] + "-" + alinha_w3[i:]
    alinha_z = alinha_z[:i] + "-" + alinha_z[i:]
  i += 1
 with open("saida.txt", "w", encoding="utf-8") as arquivo_s:
     print(alinha_w, file=arquivo_s)
     print(alinha_s,file=arquivo_s)
     print(alinha_t, file=arquivo_s)
     print(alinha_y, file=arquivo_s)
     print(alinha_z, file=arquivo_s)
 print("")
 alinhamento = MultipleSeqAlignment([
    SeqRecord(Seq(alinha_w), id="Maribacter aestuarii"),
    SeqRecord(Seq(alinha_s), id="Maribacter halichondriae"),
    SeqRecord(Seq(alinha_t), id="Maribacter cobaltidurans"),
    SeqRecord(Seq(alinha_y), id="Maribacter_dokdonensis"),
    SeqRecord(Seq(alinha_z), id="Maribacter hydrothermalis"),
 ])
 calc = DistanceCalculator("identity")
 matriz_dist = calc.get_distance(alinhamento)
 matriz_D = ["Maribacter aestuarii","Maribacter halichondriae","Maribacter cobaltidurans","Maribacter_dokdonensis","Maribacter hydrothermalis"]
 matriz_C = []
 for nome in  matriz_dist.names :
    linha = []
    for nome1 in matriz_dist.names:
        ident = (1.0 - matriz_dist[nome,nome1]) * 100
        linha.append(round(ident, 2))
    matriz_C.append(linha)
 for i in range(0,5) :
  for j in range (0,5) :
    if i == j or i > j :
      continue
    else:
     print("Identidade Par-a-Par entre ",matriz_D[i],"e",matriz_D[j],"é :" , matriz_C[i][j],"%")
s_dna_A = arquivo("Fasta_1.fna","dnaA")
w_dna_A  = arquivo("Fasta_2.fna","dnaA")
t_dna_A = arquivo("Fasta_3.fna","dnaA")
y_dna_A = arquivo("Fasta_4.fna","dnaA")
z_dna_A = arquivo("Fasta_5.fna","dnaA")
s_dna_B = arquivo("Fasta_1.fna","dnaB")
w_dna_B  = arquivo("Fasta_2.fna","dnaB")
t_dna_B = arquivo("Fasta_3.fna","dnaB")
y_dna_B = arquivo("Fasta_4.fna","dnaB")
z_dna_B = arquivo("Fasta_5.fna","dnaB")
s_gyrB = arquivo("Fasta_1.fna","gyrB")
w_gyrB = arquivo("Fasta_2.fna","gyrB")
t_gyrB = arquivo("Fasta_3.fna","gyrB")
y_gyrB = arquivo("Fasta_4.fna","gyrB")
z_gyrB = arquivo("Fasta_5.fna","gyrB")
comparacao_genes(s_dna_A,w_dna_A,t_dna_A,y_dna_A,z_dna_A)
comparacao_genes(s_dna_B,w_dna_B,t_dna_B,y_dna_B,z_dna_B)
comparacao_genes(s_gyrB,w_gyrB,t_gyrB,y_gyrB,z_dna_B)






