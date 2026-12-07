process DownloadFluMutDB {
    tag "FluMutDB"

    memory '500 MB'
    time '1h'

    output:
    path('flumut_db.sqlite')

    script:
    """
    flumut --download-db flumut_db.sqlite
    """
}


process FluMut {
    tag "${id}"

    memory '2 GB'
    time '1h'

    input:
    tuple val(id), path(fasta)
    path(database)

    output:
    tuple val(id), path("${id}_flumut.xlsm"), topic: 'results'

    script:
    """
    flumut -D ${database} -x ${id}_flumut.xlsm ${fasta} 
    """
}
