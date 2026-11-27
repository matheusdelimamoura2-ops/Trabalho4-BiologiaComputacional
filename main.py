import sys
sys.setrecursionlimit(3000)
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio import Phylo
i = 0
j = 0
def arquivo(st):
 sequencia = []
 with open(st, "r") as file:
  for linha in file:
   linha = linha.strip()
   if not linha or linha.startswith('>'):
    continue
   sequencia.append(linha)
  return "".join(sequencia)
def p(s,t,i,j):
    if s[i-1] == t[j-1]:
        return 1
    elif s[i-1] != t[j-1] :
        return -1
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
g,p_1,p_2 = entrada()
s = arquivo("Fasta_1.fna")
w = arquivo("Fasta_2.fna")
t = arquivo("Fasta_3.fna")
y = arquivo("Fasta_4.fna")
z = arquivo("Fasta_5.fna")
s = s[0:1425]
w = w[0:1425]
t = t[4019924:4021349]
y = y[138:1563]
z = z[17:1442]
lista_A = [s,w,t,y,z]
matriz_A = [[0 for _ in range(5)] for _ in range(5)]
soma = 0
lista_B = []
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
print(lista_B)
print(index_A+1)
m_sim = similaridade(w, s, g)
alinha_s_0,alinha_w = alinha(w,t,len(s),len(w),m_sim)
m_sim = similaridade(w,t, g)
alinha_s_1,alinha_t = alinha(w,t,len(s), len(t),m_sim)
m_sim = similaridade(w, y, g)
alinha_s_2,alinha_y =  alinha(w,y,len(s), len(y),m_sim)
m_sim = similaridade(w, z, g)
alinha_s_3,alinha_z = alinha(w,z,len(s), len(z),m_sim)
i = 0
while i < max(len(alinha_s_0),len(alinha_s_1),len(alinha_s_2),len(alinha_s_3)):
 if i >= len(alinha_s_0):
    alinha_s_0 += "-"
    alinha_w += "-"
 if i >= len(alinha_s_1):
     alinha_s_1 += "-"
     alinha_t += "-"
 if i >= len(alinha_s_2):
    alinha_s_2 += "-"
    alinha_y += "-"
 if i >= len(alinha_s_3):
    alinha_s_3 += "-"
    alinha_z += "-"
 gap = (alinha_s_0[i] == "-" or alinha_s_1[i] == "-" or  alinha_s_2[i] == "-" or alinha_s_3[i] == "-")
 if gap :
  if alinha_s_0[i] != "-" :
      alinha_s_0 = alinha_s_0[i] + "-" + alinha_s_0[i:]
      alinha_w = alinha_w[i] + "-" + alinha_w[i:]
  if alinha_s_1[i] != "-" :
      alinha_s_1 = alinha_s_1[:i] + "-" + alinha_s_1[i:]
      alinha_t = alinha_t[:i] + "-" + alinha_t[i:]
  if alinha_s_2[i] != "-":
     alinha_s_2 = alinha_s_2[:i] + "-" + alinha_s_2[i:]
     alinha_y = alinha_y[:i] + "-" + alinha_y[i:]
  if alinha_s_3[i] != "-":
     alinha_s_3 = alinha_s_3[:i] + "-" + alinha_s_3[i:]
     alinha_z = alinha_z[:i] + "-" + alinha_z[i:]
 i += 1
print(alinha_s_0)
print(alinha_w)
print(alinha_t)
print(alinha_y)
print(alinha_z)
alinhamento = MultipleSeqAlignment([
    SeqRecord(Seq(alinha_s_0), id="Maribacter aestuarii"),
    SeqRecord(Seq(alinha_w), id="Maribacter halichondriae"),
    SeqRecord(Seq(alinha_t), id="Maribacter cobaltidurans"),
    SeqRecord(Seq(alinha_y), id="Zobellia galactanivorans"),
    SeqRecord(Seq(alinha_z), id="Cellulophaga lytica")
])
calc = DistanceCalculator("identity")
matriz_dist = calc.get_distance(alinhamento)
construtor = DistanceTreeConstructor()
arvore = construtor.nj(matriz_dist)
arvore.root_with_outgroup({"name": "Cellulophaga lytica"})
Phylo.draw_ascii(arvore)
Phylo.write(arvore, "arvore.nwk", "newick")



