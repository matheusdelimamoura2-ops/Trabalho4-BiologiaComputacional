from Bio import SeqIO
from Bio.Align import PairwiseAligner
alinha_A = PairwiseAligner()
alinha_A.mode = "global"
alinha_A.match_score = 1.0
alinha_A.mismatch_score = -1.0
alinha_A.open_gap_score = -8.0
alinha_A.extend_gap_score = -1.0
def arquivo(st,gene):
    alvo_tag = f"[gene={gene}]"
    for record in SeqIO.parse(st, "fasta"):
     if alvo_tag in record.description:
       return str(record.seq)
def identidade(str1,str2):
    tam = 0
    match = 0
    for a ,b in zip(str1,str2) :
      if a == "-" and b == "-" :
         continue
      tam += 1
      if a == b :
       match += 1
    return round(match/tam * 100 , 2)
def alinha(s,t) :
 melhor = alinha_A.align(s,t)[0]
 return str(melhor[0]),str(melhor[1])
def comparacao_genes(s,w,t,y,z):
 global alinhamento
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
     matriz_A[i][j] = alinha_A.score(lista_A[i],lista_A[j])
     soma += matriz_A[i][j]
     if j == 4 :
      lista_B.append(soma)
      soma = 0
 index_A = lista_B.index(max(lista_B))
 lista_C.remove(index_A)
 alinha_0,alinha_s = alinha(lista_A[index_A],lista_A[lista_C[0]])
 alinha_1,alinha_t = alinha(lista_A[index_A],lista_A[lista_C[1]])
 alinha_2,alinha_y =  alinha(lista_A[index_A],lista_A[lista_C[2]])
 alinha_3,alinha_z = alinha(lista_A[index_A],lista_A[lista_C[3]])
 i = 0
 while i < max(len(alinha_0),len(alinha_1),len(alinha_2),len(alinha_3)) :
  if ( i < len(alinha_0) and alinha_0[i] == "-" ) or (i < len(alinha_1) and alinha_1[i] == "-" ) or (i < len(alinha_2) and alinha_2[i] == "-") or (i < len(alinha_3) and alinha_3[i] == "-") :
   if i >= len(alinha_0) or alinha_0[i] != "-" :
     alinha_0 = alinha_0[:i] + "-" + alinha_0[i:]
     alinha_s = alinha_s[:i] + "-" + alinha_s[i:]
   if i >= len(alinha_1) or alinha_1[i] != "-" :
    alinha_1 = alinha_1[:i] + "-" + alinha_1[i:]
    alinha_t = alinha_t[:i] + "-" + alinha_t[i:]
   if i >= len(alinha_2) or alinha_2[i] != "-" :
     alinha_2 = alinha_2[:i] + "-" + alinha_2[i:]
     alinha_y = alinha_y[:i] + "-" + alinha_y[i:]
   if i >= len(alinha_3) or alinha_3[i] != "-" :
    alinha_3 = alinha_3[:i] + "-" + alinha_3[i:]
    alinha_z = alinha_z[:i] + "-" + alinha_z[i:]
  i += 1
 lista_A[index_A] = alinha_0
 lista_A[lista_C[0]] = alinha_s
 lista_A[lista_C[1]] = alinha_t
 lista_A[lista_C[2]] = alinha_y
 lista_A[lista_C[3]] = alinha_z
 print("Maribacter aestuarii :      ", lista_A[0])
 print("Maribacter halichondriae :  ", lista_A[1])
 print("Maribacter cobaltidurans :  ", lista_A[2])
 print("Maribacter dokdonensis :    ", lista_A[3])
 print("Maribacter hydrothermalis : ", lista_A[4])
 matriz_dist = [[0 for _ in range(5)] for _ in range(5)]
 for i in range(0,5) :
  for j in range (0,5) :
     matriz_dist[i][j] = identidade(lista_A[i],lista_A[j])
 matriz_D = ["Maribacter aestuarii","Maribacter halichondriae","Maribacter cobaltidurans","Maribacter_dokdonensis","Maribacter hydrothermalis"]
 for i in range(0,5) :
  for j in range (0,5) :
    if i == j or i > j :
      continue
    else:
     print("Identidade Par-a-Par entre ",matriz_D[i],"e",matriz_D[j],"é :" , matriz_dist[i][j],"%")
s_dna_A = arquivo("Maribacter_aestuarii.fna","dnaA")
w_dna_A  = arquivo("Maribacter_halichondriae.fna","dnaA")
t_dna_A = arquivo("Maribacter_cobaltidurans.fna","dnaA")
y_dna_A = arquivo("Maribacter_dokdonensis.fna","dnaA")
z_dna_A = arquivo(".Maribacter_hydrothermalis.fna","dnaA")
s_dna_B = arquivo("Maribacter_aestuarii.fna","dnaB")
w_dna_B  = arquivo("Maribacter_halichondriae.fna","dnaB")
t_dna_B = arquivo("Maribacter_cobaltidurans.fna","dnaB")
y_dna_B = arquivo("Maribacter_dokdonensis.fna","dnaB")
z_dna_B = arquivo(".Maribacter_hydrothermalis.fna","dnaB")
s_gyrB = arquivo("Maribacter_aestuarii.fna","gyrB")
w_gyrB = arquivo("Maribacter_halichondriae.fna","gyrB")
t_gyrB = arquivo("Maribacter_cobaltidurans.fna","gyrB")
y_gyrB = arquivo("Maribacter_dokdonensis.fna","gyrB")
z_gyrB = arquivo(".Maribacter_hydrothermalis.fna","gyrB")
comparacao_genes(s_dna_A,w_dna_A,t_dna_A,y_dna_A,z_dna_A)
comparacao_genes(s_dna_B,w_dna_B,t_dna_B,y_dna_B,z_dna_B)
comparacao_genes(s_gyrB,w_gyrB,t_gyrB,y_gyrB,z_gyrB)






