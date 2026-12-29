//
// End-of-run report of the tasks that gave up.
//
// Per-sample steps use errorStrategy 'ignore' once their retries are spent (see
// conf/base.config), so one sample's failure doesn't stop the run - and so a
// failure is quiet unless it is reported. Nextflow's trace file records every
// attempt of every task; this reads it and lists the tasks whose last attempt
// failed: process, tag (the sample, usually), exit status, attempts, work
// directory. The work directory is often deleted after the run, so what each of
// them printed is saved in the output directory too.
//
// Functions only (no workflow), so they can be tested on their own.
//

// Task rows of a trace file (a tab-separated text with a header line), as maps.
def parseTrace(String text) {
    def lines = text.readLines().findAll { line -> line.trim() }
    if (lines.size() < 2) {
        return []
    }
    def header = lines[0].split('\t', -1) as List
    return lines.drop(1).collect { line ->
        def cells = line.split('\t', -1) as List
        [header, cells].transpose().collectEntries { pair -> [(pair[0]): pair[1]] }
    }
}

// The tasks that gave up: for each task name, its last attempt, if it failed.
// A task that failed and was then retried successfully is not listed.
def failedTasks(List rows) {
    return rows
        .groupBy { row -> row.name }
        .values()
        .collect { attempts -> attempts.max { row -> row.task_id as Integer } }
        .findAll { last -> last.status == 'FAILED' }
        .sort { row -> [row.process, row.tag] }
        .collect { last ->
            [
                process : last.process.tokenize(':').last(),
                tag     : last.tag ?: 'NA',
                exit    : last.exit,
                attempts: last.attempt ?: 'NA',
                workdir : last.workdir ?: 'NA',
            ]
        }
}

def failedTasksTsv(List tasks) {
    def rows = tasks.collect { task -> [task.process, task.tag, task.exit, task.attempts, task.workdir, task.message ?: 'NA', task.log ?: 'NA'].join('\t') }
    return (['process\ttag\texit_status\tattempts\twork_dir\tmessage\tlog_file'] + rows).join('\n') + '\n'
}

// The last few lines that a task printed, on one line, since that's usually where
// the error is. Null if it printed nothing (e.g. because it was killed).
def lastMessage(String text) {
    def lines = text.replaceAll(/\u001B\[[0-9;?]*[A-Za-z]/, '')   // colours
        .split('\n')
        .collect { line -> line.replaceFirst(/\r+$/, '').tokenize('\r') }   // progress bars overwrite their line
        .collect { parts -> parts ? parts.last().replaceAll(/\s+/, ' ').trim() : '' }
        .findAll { line -> line }
    def message = lines.takeRight(3).join(' | ')
    return message.size() > 500 ? '...' + message[-497..-1] : (message ?: null)
}

// The end of what a task printed, from its work directory: .command.log has both
// output and errors, and the scheduler's own messages. Null if there's nothing.
def taskOutput(String workdir) {
    def max_bytes = 100000
    def printed = ['.command.log', '.command.err', '.command.out']
        .collect { name -> file("${workdir}/${name}") }
        .find { log -> log.exists() && log.size() > 0 }
    if (!printed) {
        return null
    }
    return printed.withInputStream { stream ->
        stream.skipNBytes(Math.max(0, printed.size() - max_bytes))
        new String(stream.readNBytes(max_bytes), 'UTF-8')
    }
}

// Save what each failed task printed in `log_dir`, as <process>.<tag>.log. Returns
// the tasks, with the name of their `log` and the end of it as `message`. Never
// fails: this only helps to explain a failure.
def saveTaskLogs(List tasks, log_dir) {
    if (log_dir.exists()) {
        log_dir.deleteDir()   // from before the run was resumed
    }
    def used = [] as Set
    return tasks.collect { task ->
        try {
            def text = task.workdir.toString().startsWith('/') ? taskOutput(task.workdir.toString()) : null
            if (!text) {
                return task
            }
            def base = "${task.process}.${task.tag}".replaceAll(/[^A-Za-z0-9._-]/, '_')
            def name = used.contains(base) ? "${base}.${used.size() + 1}" : base
            used.add(name)
            log_dir.mkdirs()
            log_dir.resolve("${name}.log").text = text
            return task + [log: "${name}.log".toString(), message: lastMessage(text)]
        }
        catch (Exception e) {
            log.warn("Couldn't save what ${task.process} (${task.tag}) printed: ${e.message}")
            return task
        }
    }
}
