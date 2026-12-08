#!/usr/bin/perl
# ==============================================================================
# header_fasta.pl — Renombrado estandarizado de encabezados FASTA
# ==============================================================================
# Nota de clase:
#   Antes de correr agrupamientos globales (MMseqs2) o búsquedas masivas con
#   DIAMOND sobre casi dos mil genomas, necesitamos que cada proteína tenga un
#   identificador corto, único y rastreable al genoma de origen (por ejemplo:
#   >GCF_000006805_1 ...). Si dejamos los encabezados originales de Prodigal o
#   de NCBI, es muy fácil que se repitan nombres entre genomas distintos o que
#   se pierda el vínculo directo con el GCF_ID al parsear tablas TSV.
#
# Qué hace este script:
#   Cambia cada uno de los identificadores de un archivo FASTA a:
#     >prefix_# <encabezado_original>
#   donde:
#     - prefix (primer argumento): prefijo deseado (en este proyecto, el GCF_ID
#       del genoma, p. ej. GCF_000006805).
#     - # : contador secuencial entero (1, 2, 3, ...) para cada secuencia.
#     - Ojo: al sustituir ">" por "prefix_# ", se conserva intacta la metadata
#       original de Prodigal (contig_orf, coordenadas, gc_cont=...) después del
#       espacio. Eso es clave porque scripts posteriores (01, 03, 04 y 16) leen
#       ese segundo campo para saber en qué cóntigo/plásmido está cada gen y cuál
#       es su contenido de GC.
#
# Archivos de entrada:
#   - $ARGV[0]: prefijo (texto plano, p. ej. GCF_000006805).
#   - $ARGV[1]: archivo FASTA original (p. ej. proteínas predichas por Prodigal).
#
# Archivos de salida:
#   - <archivo_entrada>.numbered.fas : FASTA renombrado con secuencias en una
#     sola línea por entrada, listo para comprimir como <GCF>_proteins_named.faa.gz.
#
# Criterios de procesamiento:
#   - Omite líneas en blanco y elimina espacios internos dentro de la secuencia.
#   - No filtra ni descarta secuencias; mantiene el 100% del proteoma en orden.
#
# Uso:
#   perl header_fasta.pl <prefijo> <archivo.fasta>
#   Ejemplo: perl header_fasta.pl GCF_000006805 GCF_000006805_proteins.faa
#
# Autor original: Luis David Alcaraz (2013-04-11; originalmente diseñado para
#   renombrar FASTAs desmultiplexados para QIIME y reutilizado aquí para
#   estandarizar los proteomas de Archaea).
# ==============================================================================

# Leemos el prefijo y el nombre del archivo FASTA desde los argumentos de consola
@ARGV == 2 or die "Usage: $0 <prefix> <input.fasta>\n";
my $prefix = $ARGV[0]; chomp $prefix;
my $f =  1;

my $fasta_file = $ARGV [1]; chomp $fasta_file;

# Abrimos el archivo de entrada y creamos el archivo de salida <fasta>.numbered.fas
my $fh;
open($fh, '<', $fasta_file) or die "can't open $fasta_file: $!\n";
open(OUT, '>', "$fasta_file.numbered.fas") || die "can't open $fasta_file.numbered.fas\n";

# Recorremos secuencia por secuencia (streaming) para no cargar archivos grandes en RAM
my %sequence_data;
while (read_fasta_sequence($fh, \%sequence_data)) {
   print OUT ">$sequence_data{header}\n$sequence_data{seq}\n";
}

close $fh;
close OUT;

# Subrutina auxiliar: lee un registro FASTA completo a la vez, antepone
# "<prefix>_<contador> " al encabezado original y concatena la secuencia.
sub read_fasta_sequence {
   my ($fh, $seq_info) = @_;

   $seq_info->{seq} = undef; # limpiamos la secuencia anterior

   # Recuperamos el encabezado que quedó en espera en la iteración previa
   $seq_info->{header} = $seq_info->{next_header} if $seq_info->{next_header};

   my $file_not_empty = 0;
   while (<$fh>) {
  	$file_not_empty = 1;
  	next if /^\s*$/;  # ignoramos líneas vacías
  	chomp;    

  	if (/^>/) { # línea de encabezado FASTA
     	my $h = $_;    
     	$h =~ s/>/$prefix\_$f\ /;
     $f++;
     	if ($seq_info->{header}) {
        	$seq_info->{next_header} = $h;
        	return $seq_info;
       
     	}         	 
     	else { # primera secuencia del archivo
        	$seq_info->{header} = $h;
     	}         	 
  	}    	 
  	else {    
        s/\s+//g;  # eliminamos espacios en blanco accidentales
     	s/\n\n/\n/;
     	$seq_info->{seq} .= $_;
  	}    	 
   }    

   if ($file_not_empty && defined $seq_info->{header}) {
  	return $seq_info;
   }    
   else {
  	# Limpieza final al alcanzar EOF (fin de archivo)
  	$seq_info->{header} = $seq_info->{seq} = $seq_info->{next_header} = undef;

  	return;   
   }    
}

