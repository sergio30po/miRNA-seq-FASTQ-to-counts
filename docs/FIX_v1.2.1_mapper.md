# v1.2.1: reparación de ruta Bowtie1 en mapper.pl (24/11/2026)

## Evidencia de fallo confirmada

En WSL, `mapper.pl` se invocó con prefijo del índice GRCh38 bajo una ruta de Windows con espacios. `bowtie.log` registró `Extra parameter(s) specified: "Tesis", "Doctoral/01.", ...` y 0/8.115.991 lecturas mapeadas, por lo que no se generó `genome.arf`. **No es un hallazgo de mala calidad de las lecturas.**

## Corrección

`run_mapper` crea durante la ejecución seis enlaces simbólicos temporales `.ebwt`/`.ebwtl` al índice GRCh38 bajo un prefijo `/tmp/mapper_*/bowtie_index`. Bowtie1 recibe la ruta temporal sin espacios, sigue los enlaces al índice original y no lo modifica. Al terminar, se eliminan los enlaces temporales automáticamente. Se conservan los parámetros de Bowtie1, las referencias originales, los FASTQ y la cuantificación por secuencia madura de 1.2.0.

La versión 1.2.1 fue comprobada con pruebas sintéticas que simulan un índice con espacios y una ejecución controlada de mapper. **No se ha ejecutado aún el piloto real end-to-end en WSL con esta versión.** Conservar carpeta del intento fallido, y usar output nuevo.